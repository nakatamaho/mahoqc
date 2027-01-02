# Derivation of the M3 Hartree–Fock equations

Use real spatial functions and orthonormal occupied spin orbitals. Adopt the
[notation](../../formulation/notation.md) and work at fixed nuclei and spin
counts. This derivation is independent of software; see the [source notes](../../notes/scf/m3-scf-notes.md#sources-consulted)
and [verification plan](../../verification/scf.md). Intermediate equations
that do not themselves specify implementation have local canonical anchors.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`SCF-EQ-101`](#scf-eq-101) | Determinant energy in spin orbitals | [`SCF-EQ-101`](#scf-eq-101) |
| [`RHF-EQ-101`](#rhf-eq-101) | Closed-shell energy in occupied spatial orbitals | [`RHF-EQ-101`](#rhf-eq-101) |
| [`RHF-EQ-102`](#rhf-eq-102) | Constrained first variation of the RHF energy | [`RHF-EQ-102`](#rhf-eq-102) |
| [`UHF-EQ-101`](#uhf-eq-101) | Independent constrained first variations | [`UHF-EQ-101`](#uhf-eq-101) |
| [`SCF-EQ-102`](#scf-eq-102) | Energy derivative paired with a commutator | [`SCF-EQ-102`](#scf-eq-102) |
| [`SCF-EQ-103`](#scf-eq-103) | Defect of the frame formed from computed eigenvectors | [`SCF-EQ-103`](#scf-eq-103) |
| [`SCF-EQ-111`](#scf-eq-111) | Norm of that defect | [`SCF-EQ-111`](#scf-eq-111) |
| [`SCF-EQ-112`](#scf-eq-112) | Residual of a backward stable eigensolver | [`SCF-EQ-112`](#scf-eq-112) |
| [`SCF-EQ-109`](#scf-eq-109) | Ordinary sums and matrix products in rounded arithmetic | [`SCF-EQ-109`](#scf-eq-109) |
| [`SCF-EQ-104`](#scf-eq-104) | Sum with carried rounding errors, exact identity | [`SCF-EQ-104`](#scf-eq-104) |
| [`SCF-EQ-110`](#scf-eq-110) | Error of the sum with carried rounding errors | [`SCF-EQ-110`](#scf-eq-110) |
| [`SCF-EQ-113`](#scf-eq-113) | Error of the measured defect | [`SCF-EQ-113`](#scf-eq-113) |
| [`SCF-EQ-105`](#scf-eq-105) | Correction step with an inexact defect | [`SCF-EQ-105`](#scf-eq-105) |
| [`SCF-EQ-106`](#scf-eq-106) | Errors of storing the step and of a lift | [`SCF-EQ-106`](#scf-eq-106) |
| [`SCF-EQ-107`](#scf-eq-107) | Change of the Gram matrix by errors of the coefficients or the overlap | [`SCF-EQ-107`](#scf-eq-107) |
| [`SCF-EQ-108`](#scf-eq-108) | Response of a determinant energy to a metric defect | [`SCF-EQ-108`](#scf-eq-108) |
| [`SCF-EQ-151`](#scf-eq-151) | Energy after a step with lowered occupied levels | [`SCF-EQ-051`](../../formulation/scf/hartree-fock.md#scf-eq-051) |
| [`ROH-EQ-101`](#roh-eq-101) | Shared rotation component of the derivative | [`ROH-EQ-101`](#roh-eq-101) |
| [`ROH-EQ-102`](#roh-eq-102) | Half-closed-shell exchange coupling translation | [`ROH-EQ-102`](#roh-eq-102) |
| [`UHF-EQ-102`](#uhf-eq-102) | Spin-raising norm as a sum over beta holes | [`UHF-EQ-102`](#uhf-eq-102) |
| [`DII-EQ-101`](#dii-eq-101) | DIIS objective variation | [`DII-EQ-101`](#dii-eq-101) |
| [`SCF-EQ-114`](#scf-eq-114) | Sum over ordered quartets as a sum over unique ones | [`SCF-EQ-114`](#scf-eq-114) |
| [`SCF-EQ-115`](#scf-eq-115) | Eight contributions of a quartet to the Coulomb matrix | [`SCF-EQ-007`](../../formulation/scf/hartree-fock.md#scf-eq-007) |
| [`SCF-EQ-116`](#scf-eq-116) | Eight contributions of a quartet to the exchange matrix | [`SCF-EQ-008`](../../formulation/scf/hartree-fock.md#scf-eq-008) |
| [`SCF-EQ-117`](#scf-eq-117) | Exact identity for a tree of additions | [`SCF-EQ-010`](../../formulation/scf/hartree-fock.md#scf-eq-010) |
| [`SCF-EQ-118`](#scf-eq-118) | Size of the rounding errors in such a tree | [`SCF-EQ-011`](../../formulation/scf/hartree-fock.md#scf-eq-011) |
| [`SCF-EQ-119`](#scf-eq-119) | Error of one accumulated element | [`SCF-EQ-011`](../../formulation/scf/hartree-fock.md#scf-eq-011) |

<a id="determinant-expectation-and-density-contraction"></a>
## Determinant expectation and density contraction

Expand the normalized determinant in permutations. For a one-body operator,
only terms that agree on all spectator orbitals survive orthonormal
integration. For a two-body operator there are two survivor patterns: the
identity on the active pair and its transposition, with the opposite sign.
Summing over *ordered* occupied pairs therefore requires a factor of one
half. Equivalently, with the antisymmetrized integral of
[`NOT-EQ-015`](../../formulation/notation.md#not-eq-015),

<a id="scf-eq-101"></a>
**Equation `SCF-EQ-101`**

$$
E-E_{\mathrm{nuc}}=\sum_{P\,\mathrm{occ}}\langle P|\hat h|P\rangle+\tfrac12\sum_{P\,\mathrm{occ}}\sum_{Q\,\mathrm{occ}}\langle PQ\Vert PQ\rangle.
$$

Here $E_{\mathrm{nuc}}$ is nuclear repulsion and $\hat h$ is the kinetic
plus electron–nuclear one-electron operator. Expand each orbital by
[`NOT-EQ-005`](../../formulation/notation.md#not-eq-005). The occupied spin
sum of the two coefficients on each orbital gives the spin density
$P^{\sigma}$. Then contract term by term:

- The one-electron term pairs $h_{\mu\nu}$ with $P_{\nu\mu}$, where $P$ is
  the sum of the spin densities. This is $\operatorname{Tr}(Ph)$.
- The direct term pairs $P_{\nu\mu}$ with $P_{\lambda\kappa}$ against
  $(\mu\nu|\lambda\kappa)$. Both spin sums are unrestricted, giving
  $\tfrac12\operatorname{Tr}(P\mathcal J[P])$.
- Exchange pairs $P^{\sigma}_{\nu\mu}$ with $P^{\sigma}_{\lambda\kappa}$
  against $(\mu\lambda|\nu\kappa)$. Opposite-spin terms vanish by spin
  orthogonality, giving $-\tfrac12\sum_{\sigma}\operatorname{Tr}(P^{\sigma}\mathcal K[P^{\sigma}])$.

These are the maps in [`SCF-EQ-001`](../../formulation/scf/hartree-fock.md#scf-eq-001)
and the energy terms in [`UHF-EQ-003`](../../formulation/scf/hartree-fock.md#uhf-eq-003).
The integral permutations interchange the two density factors in each
quadratic trace. Differentiation therefore gives two identical contributions,
which cancel the prefactor one half.

<a id="rhf-variation-and-canonical-orbitals"></a>
## RHF: variation and canonical orbitals

A spatial pair gives two one-body terms, four direct terms and two exchange
terms in the ordered spin sum. Therefore the closed-shell energy is

<a id="rhf-eq-101"></a>
**Equation `RHF-EQ-101`**

$$
E=E_{\mathrm{nuc}}+2\sum_i h_{ii}+\sum_i\sum_j\big[2(ii|jj)-(ij|ji)\big].
$$

Equivalently, setting $P^{\alpha}=P^{\beta}=P/2$ yields
[`RHF-EQ-001`](../../formulation/scf/hartree-fock.md#rhf-eq-001). This is the
closed-shell energy of Roothaan (1951), Eq. (20); compare MEST Eqs.
(10.6.2)–(10.6.5) and (10.7.5)–(10.7.7). With symmetric multipliers $L$ and
$C_{\mathrm c}$ varied subject to orthonormality, the differential follows
from $\delta E=\operatorname{Tr}(F\delta P)$:

<a id="rhf-eq-102"></a>
**Equation `RHF-EQ-102`**

$$
\delta\big[E-2\operatorname{Tr}(L(C_{\mathrm c}^TSC_{\mathrm c}-I))\big]
=4\operatorname{Tr}\big[(\delta C_{\mathrm c})^T(FC_{\mathrm c}-SC_{\mathrm c}L)\big].
$$

Vary in the span of $X$. Arbitrary retained coefficients imply the projected
occupied equation; multiplying by $C_{\mathrm c}^T$ gives a symmetric $L$.
An occupied rotation diagonalizes $L$ without changing $P$; the symmetric
projected operator also leaves the complementary space invariant and can be
diagonalized there. This gives [`RHF-EQ-002`](../../formulation/scf/hartree-fock.md#rhf-eq-002),
including when no complement remains. Compare Roothaan (1951), Eqs. (27)–(35)
and (57)–(60), Hall (1951), Eq. (2.10) in orthogonal functions, and MEST
Eqs. (10.6.8)–(10.6.18). Canonicalization concerns the orbital representation,
not which determinant minimizes the energy (MEST Sec. 10.3.5).

<a id="uhf-independent-variations"></a>
## UHF: independent variations

For arbitrary variations of the two occupied coefficient sets, the energy
variation is $\sum_{\sigma}\operatorname{Tr}(F^{\sigma}\delta P^{\sigma})$.
Each spin has its own constraint and symmetric $L^{\sigma}$; opposite-spin
spatial orbitals need not be orthogonal because the spin functions already
are. With $C^{\sigma}_{\mathrm{occ}}$ abbreviated as $Z^{\sigma}$,

<a id="uhf-eq-101"></a>
**Equation `UHF-EQ-101`**

$$
\delta\left[E-\sum_{\sigma}\operatorname{Tr}(L^{\sigma}((Z^{\sigma})^TSZ^{\sigma}-I))\right]
=2\sum_{\sigma}\operatorname{Tr}\left[(\delta Z^{\sigma})^T(F^{\sigma}Z^{\sigma}-SZ^{\sigma}L^{\sigma})\right].
$$

The same occupied and complementary diagonalization argument applies to
*each* spin block. This derives the [Pople–Nesbet equations](../../formulation/scf/hartree-fock.md#uhf-eq-002)
(compare Pople and Nesbet Eqs. (2), (5)–(7)). Equal alpha and beta occupied
subspaces reduce to RHF; equal electron counts alone are not sufficient.

<a id="orthogonalization-truncation-and-stationarity"></a>
## Orthogonalization, truncation and stationarity

In the spectral resolution of $S$, coordinate rotation by retained overlap
eigenvectors gives overlap $\operatorname{diag}(s_{\mathrm r})$; scaling each
column by its inverse square root gives identity. This derives
[`SCF-EQ-002`](../../formulation/scf/hartree-fock.md#scf-eq-002); in full rank
compare [Loos (2026)](../../references/bibliography.md#loos-2026), Eq. (2.45).
Discarded coordinates are fixed at zero, not optimized or reintroduced
by the Fock operator. Variations are then Galerkin variations: multiply the residual by
$X^T$, rather than demanding that discarded rows of the full AO equation
vanish. The projected equation is obtained by inserting $C=X\widetilde C$
and differentiating with respect to $\widetilde C$; the two-electron terms
still use the original AOs. The trace and idempotency identities follow by
cyclic trace and $C^TSC=I$ without any inverse of $S$ (compare MEST
Eqs. (10.7.20)–(10.7.27), where the density normalization differs).

In orthogonal coordinates let $A$ be any real antisymmetric generator and
rotate via $\widetilde C(t)=\exp(tA)\widetilde C$ ($t$ a rotation parameter).
Then the first derivative of the density is $[A,\widetilde D]$. The energy
variation for each independent RHF or UHF block is

<a id="scf-eq-102"></a>
**Equation `SCF-EQ-102`**

$$
\operatorname{Tr}\big(\widetilde F[A,\widetilde D]\big)=\operatorname{Tr}\big((\widetilde D\widetilde F-\widetilde F\widetilde D) A\big).
$$

The trace bilinear form on real antisymmetric matrices is nondegenerate
(take $A$ equal to the negative of the matrix being paired). Hence the
commutator vanishes precisely at stationarity. Inserting $D=X\widetilde D X^T$
and $X^TSX=I$ recovers [`SCF-EQ-004`](../../formulation/scf/hartree-fock.md#scf-eq-004),
including for rectangular $X$. Keep one fixed retained frame so DIIS can
compare error entries across iterations.

For example, take two normalized AOs with mutual overlap $3/4$. In the
symmetric and antisymmetric overlap eigenbasis, $S$ has diagonal entries
$7/4$ and $1/4$. Cut at $1/2$, so $X$ is a two-row column with entries
$2/\sqrt7$ and zero in those coordinates. Take a symmetric Fock matrix
with diagonal entries $2,3$ and off-diagonal entry $1$ in the same basis.
Then $X^TSX=1$ and $X^TFX=8/7$. A unit-occupation orbital $C=X$ has density
$D=XX^T$. The projected commutator is zero because the two retained matrices
are scalars. But $DS$ and $SD$ both have diagonal entries $1,0$ in the
full overlap eigenbasis. Thus $FDS-SDF$ has off-diagonal entries $-1,1$.
The dropped direction is coupled to the occupied orbital, but is not an
allowed variation.

<a id="rounding-errors-of-the-retained-frame"></a>
## Rounding errors of the retained frame

This section explains why a stored frame $X$ misses $X^TSX=I$, what the step
[`SCF-EQ-006`](../../formulation/scf/hartree-fock.md#scf-eq-006) can repair, and
what remains. It proves bounds with their dimension factors. It does not give
the limits at which a program refuses a frame: those are empirical and
belong to the [design](../../design/linear-algebra.md#metric-orthonormality).
The [notes](../../notes/scf/m3-scf-notes.md#metric-step) compare the results
with the sources.

**Symbols** are those of the [metric notation](../../formulation/notation.md#metric-notation):
spacing $e$ and unit roundoff $\varepsilon_p=e/2$, computed values, norms, $|M|$, defects $\Delta$ with a subscript,
$s_{\min}$, $s_{\max}$, $\operatorname{cond}_{\mathrm r}$ and $\varepsilon_{[m]}$. The indices $u,v$ label retained modes, and $\nu$
counts the terms of a sum.

**Assumptions**

- <a id="scf-as-001"></a>**`SCF-AS-001` (rounding).** Binary arithmetic with
  $p$ bits. Every addition, subtraction, product, quotient, square root and fused
  multiply-add returns the exact result rounded to nearest, ties to even. The compiler neither reorders nor contracts operations.
  Every $m$ below satisfies $m\varepsilon_p<1$.
- <a id="scf-as-002"></a>**`SCF-AS-002` (range).** No overflow and no loss by underflow: every
  rounded result, quotients included, has a relative error of at most $\varepsilon_p$, and the
  rounding error of every product and sum below is a number of the type. Gradual underflow alone does
  not ensure this: half of the smallest positive number rounds to zero.
- <a id="scf-as-003"></a>**`SCF-AS-003` (metric).** $S$ is the stored matrix,
  symmetric and positive semidefinite; the retained eigenvalues are positive.
  Errors of the integrals in $S$ are not errors of the frame and enter only
  through [`SCF-EQ-107`](#scf-eq-107).
- <a id="scf-as-004"></a>**`SCF-AS-004` (eigensolver).** The eigensolver is
  backward stable: its result is close to the exact eigensystem of a matrix
  close to $S$, in the sense of [`SCF-EQ-112`](#scf-eq-112). The size of the
  two errors is of order $\varepsilon_p$ with a factor that depends on $K$ and is **not known**.
- <a id="scf-as-005"></a>**`SCF-AS-005` (regime of the orders).** Statements with the words "of order" or "to first order"
  compare types of growing precision at fixed dimensions and a fixed spectrum. They need errors small against one,
  computed $\bar s_{\min}$ and $\bar s_{\max}$ close to the exact ones, and columns in the exact retained
  span. The equations and the bounds do not need this unless they say so.

### Origin of the defect

Let $\bar U$ hold the computed eigenvectors of the retained modes and
$\Sigma=\operatorname{diag}(\bar s_{\mathrm r})$ the computed eigenvalues. Define
the residual $R_U=S\bar U-\bar U\Sigma$ and $\Delta_U=\bar U^T\bar U-I$. Insert
$S\bar U=\bar U\Sigma+R_U$ into the Gram matrix of $X_0=\bar U\Sigma^{-1/2}$:

<a id="scf-eq-103"></a>
**Equation `SCF-EQ-103`**

$$
X_0^TSX_0-I=\Sigma^{-1/2}\left(\Delta_U\Sigma+\bar U^TR_U\right)\Sigma^{-1/2}.
$$

This is exact for any $\bar U$ and any positive $\Sigma$. In the first term the
entry $uv$ of $\Delta_U$ is multiplied by $(\bar s_v/\bar s_u)^{1/2}$, in the
second that of $\bar U^TR_U$ by $(\bar s_u\bar s_v)^{-1/2}$. Hence

<a id="scf-eq-111"></a>
**Equation `SCF-EQ-111`**

$$
\|\Delta_{X_0}\|_{\mathrm F}\le\left(\frac{\bar s_{\max}}{\bar s_{\min}}\right)^{1/2}\|\Delta_U\|_{\mathrm F}
+\frac{\|\bar U\|_2\|R_U\|_{\mathrm F}}{\bar s_{\min}}.
$$

For a backward stable solver write $\bar U=Q+Z_U$, where the columns of $Q$ are
exactly orthonormal and $(S+M)Q=Q\Sigma$ with a symmetric $M$. Then

<a id="scf-eq-112"></a>
**Equation `SCF-EQ-112`**

$$
R_U=-MQ+SZ_U-Z_U\Sigma,\qquad
\|R_U\|_{\mathrm F}\le\|M\|_{\mathrm F}+(\|S\|_2+\|\Sigma\|_2)\|Z_U\|_{\mathrm F},\qquad
\|\Delta_U\|_{\mathrm F}\le2\|Z_U\|_{\mathrm F}+\|Z_U\|_{\mathrm F}^2.
$$

With $\|Z_U\|_{\mathrm F}$ of order $\varepsilon_p$ and $\|M\|_{\mathrm F}$ of
order $\varepsilon_ps_{\max}$ the residual gives, under [`SCF-AS-005`](#scf-as-005), a defect of order
$\varepsilon_p\operatorname{cond}_{\mathrm r}$, the lost orthogonality one of
order $\varepsilon_p\operatorname{cond}_{\mathrm r}^{1/2}$ only, both times the
unknown factor of [`SCF-AS-004`](#scf-as-004). The bound need not be reached.
Backward stability does **not** ensure the regime near a very small retained eigenvalue: for $S=\operatorname{diag}(1,\varepsilon_p)$
with exact eigenvectors and the computed second eigenvalue $\varepsilon_p^2$, an error below $\varepsilon_p$, the
defect is $1/\varepsilon_p-1$. Such a frame is refused.
Taking the root and dividing changes each entry of $X_0$ by at most a relative
$2\varepsilon_p/(1-2\varepsilon_p)$; [`SCF-EQ-107`](#scf-eq-107) gives the effect.

### Products and sums

A product of $m$ factors, each between $1-\varepsilon_p$ and $1+\varepsilon_p$, differs from
one by at most $(1+\varepsilon_p)^m-1$. Bernoulli's inequality for $(1-\varepsilon_p)^m$ and
$1+\varepsilon_p\le(1-\varepsilon_p)^{-1}$ bound this by $\varepsilon_{[m]}$ below. In a sum of
$m$ products no term passes more than $m$ roundings, in any order of addition.
So for an ordinary product of matrices with contracted length $m$

<a id="scf-eq-109"></a>
**Equation `SCF-EQ-109`**

$$
\varepsilon_{[m]}=\frac{m\varepsilon_p}{1-m\varepsilon_p},\qquad
|\mathrm{fl}(AB)-AB|\le\varepsilon_{[m]}|A||B|.
$$

The bound is relative to $|A||B|$, not to $AB$. The columns $x_v$ of a frame with a small
$s_v$ are long, but $Sx_v$ is short: the sum cancels, and the error does not.

Now carry the errors along. For the sum of the terms $a_{\nu}x_{\nu}$, $\nu=1,\ldots,m$,
let $p_{\nu}=\mathrm{fl}(a_{\nu}x_{\nu})$, $c_0=0$ and $c_{\nu}=\mathrm{fl}(c_{\nu-1}+p_{\nu})$ be the
rounded products and partial sums, with the errors
$r_{\nu}=a_{\nu}x_{\nu}-p_{\nu}$ and $q_{\nu}=c_{\nu-1}+p_{\nu}-c_{\nu}$. Adding these definitions, the
partial sums cancel in pairs:

<a id="scf-eq-104"></a>
**Equation `SCF-EQ-104`**

$$
\sum_{\nu=1}^ma_{\nu}x_{\nu}=c_m+\sum_{\nu=1}^m(q_{\nu}+r_{\nu}).
$$

By [`SCF-AS-001`](#scf-as-001) and [`SCF-AS-002`](#scf-as-002) every $r_{\nu}$ and
$q_{\nu}$ is itself a number of the type and can be computed without error. The
accurate product adds $\mathrm{fl}(q_{\nu}+r_{\nu})$ in a second sum of the same
precision, in the order of $\nu$, and adds the result $\bar c$ to $c_m$ at the end.

*Error.* Put $y=\sum_{\nu}a_{\nu}x_{\nu}$, $z=\sum_{\nu}|a_{\nu}x_{\nu}|$ and
$g_m=(1+\varepsilon_p)^m-1$. The rounded products have magnitudes that add up to at
most $(1+\varepsilon_p)z$. The first addition is exact, and
the exact sum in addition $\nu\ge2$ is at most $(1+\varepsilon_p)^{\nu-2}(1+\varepsilon_p)z$ in magnitude, so
the $q_{\nu}$ add up to at most
$((1+\varepsilon_p)^{m-1}-1)(1+\varepsilon_p)z$ and the $r_{\nu}$ to at most
$\varepsilon_pz$; together at most $g_mz$. The second sum has at most $m$
roundings per term and misses its exact value by at most $g_m^2z$. The last
addition is one rounding of $c_m+\bar c$. For $t=m\varepsilon_p<1$ one has
$g_m\le\mathrm e^t-1\le t/(1-t/2)$, the last because $j!\ge2^{j-1}$ in the exponential series, and $(1+\varepsilon_p)^{1/2}\le1+t/2$, therefore
$(1+\varepsilon_p)^{1/2}g_m\le t/(1-t)=\varepsilon_{[m]}$, and

<a id="scf-eq-110"></a>
**Equation `SCF-EQ-110`**

$$
|\mathrm{fl}(c_m+\bar c)-y|\le\varepsilon_p|y|+(1+\varepsilon_p)g_m^2z\le\varepsilon_p|y|+\varepsilon_{[m]}^2z.
$$

The first term is the rounding of the result, the second is quadratic in $\varepsilon_p$. The result is **not** the exact sum
rounded once: the second sum is rounded too. For the terms
$1,\varepsilon_p,\varepsilon_p^2,-1,-\varepsilon_p$ it returns zero instead
of $\varepsilon_p^2$ (with ties to even, as assumed).

### Measured defect

Let $\bar Y$ be the accurate product $SX$ and form $X^T\bar Y$ by an ordinary
product. The two errors, with
$\varepsilon_{[K]}+\varepsilon_p+\varepsilon_{[K]}\varepsilon_p\le\varepsilon_{[K+1]}$, give

<a id="scf-eq-113"></a>
**Equation `SCF-EQ-113`**

$$
|\mathrm{fl}(X^T\bar Y)-X^TSX|\le\varepsilon_{[K+1]}|X|^T|SX|+(1+\varepsilon_{[K]})\varepsilon_{[K]}^2|X|^T|S||X|.
$$

Subtracting one is exact for a diagonal element between $1/2$ and $2$. With an
ordinary first product the factor $\varepsilon_{[K]}^2$ becomes
$\varepsilon_{[K]}$. That is the whole difference, and it decides:

- For exact columns $x_v$ of [`SCF-EQ-002`](../../formulation/scf/hartree-fock.md#scf-eq-002),
  $\|x_v\|_2=s_v^{-1/2}$ and $\|Sx_v\|_2=s_v^{1/2}$. The entry $uv$ of $|X|^T|SX|$ is at most
  $(s_v/s_u)^{1/2}$ and its Frobenius norm at most
  $(\sum_vs_v\sum_us_u^{-1})^{1/2}\le K_{\mathrm r}\operatorname{cond}_{\mathrm r}^{1/2}$.
- The entry of $|X|^T|S||X|$ is at most $\||S|\|_2(s_us_v)^{-1/2}$ and the
  Frobenius norm at most
  $\||S|\|_2\sum_us_u^{-1}\le K^{1/2}K_{\mathrm r}\operatorname{cond}_{\mathrm r}$.
- For another orthonormal frame of the same space $\|X\|_{\mathrm F}^2$ and $\|SX\|_{\mathrm F}^2$
  are the same sums, and the norms keep their bounds; single entries need not.
- A stored frame close to such a frame changes these numbers only in higher order. For any other stored $X$
  only [`SCF-EQ-113`](#scf-eq-113) itself holds, and the test may refuse it.

So, under [`SCF-AS-005`](#scf-as-005), the ordinary product measures a defect only to the order
$\varepsilon_p\operatorname{cond}_{\mathrm r}$, as large as the defect that
[`SCF-EQ-111`](#scf-eq-111) allows. The accurate product measures it to the order
$\varepsilon_p\operatorname{cond}_{\mathrm r}^{1/2}$, as long as
$\varepsilon_{[K]}(K\operatorname{cond}_{\mathrm r})^{1/2}$ is small. The ordinary **second**
product is therefore good enough, but not free of the condition number.

### One step in rounded arithmetic

Let the measured defect be $\Delta_X+Z$, where $Z$ need not be symmetric. Put
$W=\tfrac12\Delta_X-\tfrac12\Delta_X^2$. Since
$(I+\Delta_X)(I-\tfrac12\Delta_X)=I+W$, expansion of the
Gram matrix of $X'=X(I-\tfrac12(\Delta_X+Z))$ gives exactly

<a id="scf-eq-105"></a>
**Equation `SCF-EQ-105`**

$$
\Delta_{X'}=-\tfrac34\Delta_X^2+\tfrac14\Delta_X^3-\tfrac12(Z+Z^T)
-\tfrac12(Z^TW+WZ)+\tfrac14Z^T(I+\Delta_X)Z.
$$

For $Z=0$ this is [`SCF-EQ-006`](../../formulation/scf/hartree-fock.md#scf-eq-006).
To first order the symmetric part of the measuring error is what remains; a
second step replaces it by a new one of the same size. Repeating the step
with an ordinary product is therefore no remedy. The part from $\Delta_X$ alone is not removed by a second step but
falls from order $\|\Delta_X\|^2$ to order $\|\Delta_X\|^4$. It is negligible once it is small against the measuring error,
which needs a small defect to begin with.

The step must also be stored. Form $\bar B=\mathrm{fl}(X\bar\Delta)$ with the measured
$\bar\Delta$ first and then $\bar X'=\mathrm{fl}(X-\tfrac12\bar B)$; halving is
exact. Later a lift $\bar C=\mathrm{fl}(XV)$ gives orbitals from eigenvectors $V$
in the frame. Then

<a id="scf-eq-106"></a>
**Equation `SCF-EQ-106`**

$$
|\bar X'-X(I-\tfrac12\bar\Delta)|\le\varepsilon_p|X(I-\tfrac12\bar\Delta)|
+\tfrac12(1+\varepsilon_p)\varepsilon_{[K_{\mathrm r}]}|X||\bar\Delta|,\qquad
|\bar C-XV|\le\varepsilon_{[K_{\mathrm r}]}|X||V|.
$$

The exact product $XV$ has the defect $V^T\Delta_XV+\Delta_V$. For the effect
of errors, add $Z_C$ to $C$ or $Z_S$ to $S$:

<a id="scf-eq-107"></a>
**Equation `SCF-EQ-107`**

$$
\Delta_{C+Z_C}=\Delta_C+C^TSZ_C+Z_C^TSC+Z_C^TSZ_C,\qquad
C^T(S+Z_S)C-I=\Delta_C+C^TZ_SC.
$$

With $t=\|S^{1/2}Z_C\|_{\mathrm F}\le\|S\|_2^{1/2}\|Z_C\|_{\mathrm F}$ the first change is at most
$2t(1+\|\Delta_C\|_2)^{1/2}+t^2$ in the Frobenius norm. (If rounding makes a dropped eigenvalue slightly negative,
this holds for $C$ in the exact retained span with $t=\|S\|_2^{1/2}\|Z_C\|_{\mathrm F}$.) For columns in that span
$\|C\|_2^2$ is at most $(1+\|\Delta_C\|_2)/s_{\min}$, and the second change at most this times
$\|Z_S\|_{\mathrm F}$: rounded integrals change the true metric by the order
$\varepsilon_p\operatorname{cond}_{\mathrm r}$. No correction of $X$ removes that error of the input.
An error $Z_C$ need not show in the defect at all: if $C^TSZ_C$ is
antisymmetric, the first order vanishes, as for a rotation among the orbitals. A component of $C$ along an
eigenvector of $S$ with eigenvalue zero never shows, however large: a small defect does not prove that the columns
lie in the retained span.

**What remains** of errors made after $S$ was stored. Assume [`SCF-AS-005`](#scf-as-005) and a corrected
frame. The step keeps the span exactly; storing its rounded entries does not, but the added components are of the size
$\varepsilon_p$ relative to the entries. The storage term is, to first order, at most
$2\varepsilon_p(s_{\max}\sum_us_u^{-1})^{1/2}$. Here $s_{\max}\sum_us_u^{-1}$ lies between
$\operatorname{cond}_{\mathrm r}$ and $K_{\mathrm r}\operatorname{cond}_{\mathrm r}$: it grows with the
**number** of small eigenvalues. The lift gives the same with
$\varepsilon_{[K_{\mathrm r}]}\|V\|_{\mathrm F}$ in place of $\varepsilon_p$, and adds $\Delta_V$.
All these bounds after an accurate step are of the order
$\varepsilon_p\operatorname{cond}_{\mathrm r}^{1/2}$ with factors that depend on
the dimensions. They are upper bounds, not a floor: if $S$ is diagonal with powers of
four, the stored frame can be exact. They also do not prove any limit with a fixed
factor: for 256 equal pairs of functions with overlap $1-2^{-25}$ the storage bound
is $16e(\operatorname{cond}_{\mathrm r}+1)^{1/2}$, and the
[symbolic program](#metric-verification) gives orthonormal vectors whose rounding
to binary64 alone leaves a defect of $9.4e\operatorname{cond}_{\mathrm r}^{1/2}$.

### Response of the energy

Compare orbitals $C$ with the orthonormal frame $C_0=C(I+\Delta_C)^{-1/2}$ of the
same space; to first order $C=C_0(I+\tfrac12\Delta_C)$. Take the
closed-shell energy [`RHF-EQ-001`](../../formulation/scf/hartree-fock.md#rhf-eq-001)
with $P=2C_{\mathrm c}C_{\mathrm c}^T$ from the unnormalized columns, and let $F$ be the Fock matrix of $C_0$.
From $\delta E=\operatorname{Tr}(F\delta P)$

<a id="scf-eq-108"></a>
**Equation `SCF-EQ-108`**

$$
\delta E=2\sum_i\sum_p(\Delta_C)_{pi}(C_0^TFC_0)_{pi}=2\sum_i\epsilon_i(\Delta_C)_{ii},
$$

the last form for canonical $C_0$. So $|\delta E|\le2(\sum_i\epsilon_i^2)^{1/2}\|\Delta_C\|_{\mathrm F}$ with the defect of the
occupied columns; low orbitals have the larger weights. The formula holds wherever the energy is evaluated from such
columns as they are, an SCF energy from the density $P$ included. It does not bound the error of correlated energies,
where small denominators and the response of amplitudes come in.

<a id="metric-verification"></a>
### Verification of these transformations

[`verify_metric.py`](../../../tools/symbolic/verify_metric.py) (CTest
`symbolic-metric`) proves the identities as identities of polynomials, for the orders named below. The
inequalities are proved above by hand. The program checks [`SCF-EQ-106`](#scf-eq-106), [`SCF-EQ-109`](#scf-eq-109) to
[`SCF-EQ-111`](#scf-eq-111) and [`SCF-EQ-113`](#scf-eq-113) on examples in rational arithmetic, with roots enclosed between two
rational numbers; the lift in [`SCF-EQ-106`](#scf-eq-106) is covered as an ordinary product. [`SCF-EQ-112`](#scf-eq-112) is proved in the text only.

```text
SCF-TR-001

From: SCF-EQ-002, SCF-EQ-107
To: SCF-EQ-006
Assumptions: symmetric defect of any order
Verification: tools/symbolic/verify_metric.py (exact)
```

```text
SCF-TR-002

From: SCF-EQ-006
To: SCF-EQ-105
Assumptions: symmetric defect and general measuring error of any order
Verification: tools/symbolic/verify_metric.py (exact, letters that do not commute)
```

```text
SCF-TR-003

From: S U = U Sigma + R_U
To: SCF-EQ-103
Assumptions: symmetric S, positive Sigma; three functions, two columns
Verification: tools/symbolic/verify_metric.py (exact)
```

```text
SCF-TR-004

From: definitions of the rounded products, partial sums and their errors
To: SCF-EQ-104
Assumptions: five terms; any number by induction, because the sum telescopes
Verification: tools/symbolic/verify_metric.py (exact)
```

```text
SCF-TR-005

From: definition of the metric defect
To: SCF-EQ-107 and the defect of a lift
Assumptions: symmetric S; three functions, two columns
Verification: tools/symbolic/verify_metric.py (exact)
```

```text
SCF-TR-006

From: RHF-EQ-001
To: SCF-EQ-108, first form; the canonical form follows by hand
Assumptions: real integrals with their permutations; three orbitals, two occupied
Verification: tools/symbolic/verify_metric.py (exact)
```

<a id="rohf-high-spin-determinant-and-the-single-coupling-operator"></a>
## ROHF: high-spin determinant and the single coupling operator

In ROHF the beta occupied orbitals are a subset of the alpha occupied
orbitals. Apply the same real orthogonal rotation to the common MO frame
for both spins, so nesting is preserved. Let $n_p^{\sigma}$ be the spin
occupation (zero or one) of column $p$. The derivative for a rotation of
columns $p,q$ is proportional to

<a id="roh-eq-101"></a>
**Equation `ROH-EQ-101`**

$$
(n_p^{\alpha}-n_q^{\alpha})(C^TF^{\alpha}C)_{pq}
+(n_p^{\beta}-n_q^{\beta})(C^TF^{\beta}C)_{pq}.
$$

This follows by adding the two spin versions of the trace identity, with the
same generator. For $p,q$ in closed/open, closed/virtual and open/virtual
classes the coefficients select $F^{\beta}$, $F^{\alpha}+F^{\beta}$ and
$F^{\alpha}$ respectively. Rotations within a class do not vary the energy at
all. The spin-energy formula expands to a closed–closed paired term, a
closed–open term with twice direct minus once exchange, and an open–open term
with half direct minus half exchange (ordered open pairs), besides the
one-body energy. In Roothaan (1960), Sec. 5, the half-closed-shell example
uses complete degenerate sets with parallel spins. Equations (17)–(18)
weight the one-electron term by $2$ in the closed shell and $2f$ in the
open shell. One electron per open orbital requires $2f=1$; $a=1,b=2$
then give the open-pair coefficients above. These are source shell
parameters, not fractional occupations of M3 orbitals. Equation (28)
gives the source coupling constants $0,-2$ for that choice.

In the source conventions of Eqs. (19)–(20), the open contribution carries
the factor $f$. In MahoQC notation let $W=P_{\mathrm c}+fP_{\mathrm o}$ be
the weighted density and $B=\mathcal K[P_{\mathrm o}]$ the exchange matrix
for the unit-occupation open density. The total direct and exchange maps
are $J_T=\mathcal J[W]$ and $K_T=\mathcal K[W]$. The open exchange is
$K_o=\mathcal K[fP_{\mathrm o}]=fB=B/2$ by linearity. The orbital projector
for column $C_p$ has covariant AO matrix $SC_p C_p^T S$. The retained
products with $K_o$ give $SC_p C_p^T B/2$ and $BC_p C_p^T S/2$ in
covariant form. For a closed column, the factor of two in Eq. (36) leaves
each product with weight $2\cdot 1/2\cdot 1=1$; for an open column it leaves
$2\cdot 1/2\cdot f=1/2$. The subtraction $-2K_o$ gives $-B$. Thus the
exchange correction in the paper's Eq. (36) becomes

<a id="roh-eq-102"></a>
**Equation `ROH-EQ-102`**

$$
2(M_T-K_o)\ \longmapsto\ SWB+BWS-B.
$$

The label $M_T$ here is the paper's total exchange coupling operator.
The uncorrected part $h+2\mathcal J[W]-\mathcal K[W]$ is exactly the average
of the two spin Focks. This proves the translation to
[`ROH-EQ-002`](../../formulation/scf/hartree-fock.md#roh-eq-002). In common MOs
$W$ gives the weights $w=(1,1/2,0)$ in closed, open and virtual blocks. Thus
its correction in entry $pq$ is $(w_p+w_q-1)(C^TBC)_{pq}$. Using
$F^{\beta}-F^{\alpha}=B$ yields precisely the unequal-class blocks of the
normative operator. The commutator with the total occupations $2,1,0$ scales
these blocks by occupation differences, restoring the factor of two in the
closed–virtual derivative. This proves equivalence to variational stationarity
without replacing the operator's diagonal blocks by arbitrary choices. At
stationarity each class is invariant and can be diagonalized separately as
in Eqs. (37)–(38). Such rotations preserve the class projectors exactly.
M3 adopts Eq. (36)'s operator algebra and the corresponding occupied energy
convention, not Eq. (32)'s two-operator energies or the source hypotheses
about symmetry minima. The virtual block completes the same operator.
The shared-rotation derivation needs only nesting, not degenerate sets.
The [design](../../design/scf.md#iteration-and-final-orbitals) defines
iteration occupations independently of the source.

<a id="total-spin-of-a-collinear-determinant"></a>
## Total spin of a collinear determinant

Use the spin algebra $\hat{\mathcal S}^2=\hat{\mathcal S}_z^2+\hat{\mathcal S}_z+\hat{\mathcal S}_-\hat{\mathcal S}_+$.
The determinant has fixed $\mathcal M_S$. Applying the raising operator
changes one occupied beta spin orbital to an alpha spin function on the
same spatial orbital. The component in the occupied alpha span vanishes by
antisymmetry. Contributions from different removed beta orbitals are
orthogonal because their remaining beta determinants are orthogonal. Let
$\Pi^{\alpha}$ be the spatial orthogonal projector onto occupied alpha;
the squared norm is therefore

<a id="uhf-eq-102"></a>
**Equation `UHF-EQ-102`**

$$
\|\hat{\mathcal S}_+\Psi\|^2=\sum_{i=1}^{N_{\beta}}\|(1-\Pi^{\alpha})\psi_i^{\beta}\|^2
=N_{\beta}-\sum_{i=1}^{N_{\beta}}\sum_{j=1}^{N_{\alpha}}|\langle\psi_j^{\alpha}|\psi_i^{\beta}\rangle|^2.
$$

Insert the AO expansion to obtain [`UHF-EQ-004`](../../formulation/scf/hartree-fock.md#uhf-eq-004).
In ROHF, the raised state is identically zero; in UHF the deficit in occupied
alpha overlap measures the nonnegative excess over the high-spin target.

<a id="diis"></a>
## DIIS

Approximate residuals locally by affine combination in the fixed retained
frame; the zero sought is the error of a nonlinear fixed point, not the
zero of an exact linear model. Pulay (1980) Eqs. (3)–(6) give the affine
least-squares approach; Pulay (1982) Eqs. (1)–(4) specify the residual choice.
For UHF, concatenation gives the sum of the two squared spin errors, not
squared sums of corresponding entries. With $H$ the Gram matrix,

<a id="dii-eq-101"></a>
**Equation `DII-EQ-101`**

$$
\delta\left[\tfrac12\boldsymbol c^TH\boldsymbol c+\ell(\mathbf 1^T\boldsymbol c-1)\right]
=(\delta\boldsymbol c)^T(H\boldsymbol c+\ell\mathbf 1)+\delta\ell(\mathbf 1^T\boldsymbol c-1).
$$

Stationarity gives [`DII-EQ-002`](../../formulation/scf/hartree-fock.md#dii-eq-002).
Positive semidefiniteness makes a stationary solution a constrained minimizer;
uniqueness requires that the Gram quadratic form be positive on the
zero-sum coefficient subspace. A singular Gram matrix alone does not prove
nonuniqueness of the constrained problem. Extrapolation chooses a trial
operator only; the next determinant is built by diagonalization, and its
physical energy and residual must be evaluated anew.

<a id="level-shift"></a>
## Energy after a step with lowered occupied levels

Added on 2027-01-02. Write $D^{\sigma}$ for $\widetilde D^{\sigma}$ and $F^{\sigma}$ for $\widetilde F^{\sigma}$, in orthonormal coordinates.
Assumptions: RHF or UHF, $D^{\sigma}$ and the next $D'^{\sigma}$ are projectors of the same rank $N_{\sigma}$, and $D'^{\sigma}$ occupies the lowest levels of
[`SCF-EQ-051`](../../formulation/scf/hartree-fock.md#scf-eq-051). Let $\delta^{\sigma}=D'^{\sigma}-D^{\sigma}$, and let
$\mathcal Q(\delta)=\sum_{\sigma}\operatorname{Tr}(G^{\sigma}[\delta]\delta^{\sigma})$ with the two-electron part $G^{\sigma}$ of the Fock matrix. The two-spin map $G$ is linear and self-adjoint in the trace pairing summed over both spins.
The energy is quadratic in the densities, so that
$E(D')-E(D)=\sum_{\sigma}\operatorname{Tr}(F^{\sigma}\delta^{\sigma})+\tfrac12\mathcal Q(\delta)$ exactly.

The lowest levels minimize $\operatorname{Tr}[(F^{\sigma}-\eta D^{\sigma})D'^{\sigma}]$ over the projectors of rank $N_{\sigma}$. $D^{\sigma}$ itself is one of them,
hence $\operatorname{Tr}(F^{\sigma}\delta^{\sigma})\le\eta\operatorname{Tr}(D^{\sigma}\delta^{\sigma})$. Two projectors of equal rank have
$\operatorname{Tr}(D^{\sigma}\delta^{\sigma})=\operatorname{Tr}(D^{\sigma}D'^{\sigma})-N_{\sigma}=-\tfrac12\|\delta^{\sigma}\|_{\mathrm F}^2$. Together

<a id="scf-eq-151"></a>
**Equation `SCF-EQ-151`**

$$
E(D')-E(D)\le\tfrac12\Bigl[\mathcal Q(\delta)-\eta\sum_{\sigma}\|\delta^{\sigma}\|_{\mathrm F}^2\Bigr] .
$$

If $\mathcal Q(\delta)\le q\sum_{\sigma}\|\delta^{\sigma}\|_{\mathrm F}^2$ for every $\delta$, the energy falls in every step that changes the density as soon as $\eta>q$.
For fixed $F$ and $D$, the norm of the step does not increase with $\eta$. For $\eta_1<\eta_2$, add the two minimizing inequalities, testing each minimizer against the other. This shows that the spin sum of $\operatorname{Tr}(D^{\sigma}X^{\sigma})$ for the minimizing projectors $X^{\sigma}$ does not decrease, so the sum of squared step norms does not increase. In RHF the same projector $P/2$ (the spin-summed density in orthonormal coordinates divided by two) stands for both spins, and both terms in the bound count twice. Neither the energy bound nor this comparison of steps covers fractional occupations, extrapolation or the disturbed initial diagonalization. The bound does not identify the stationary determinant reached or guarantee a decrease for $\eta<q$.
The commutator does not change, since $D^{\sigma}$ commutes with itself. The inequality is tested in the [`nddo` module](../../../modules/nddo/tests/test_components.cpp) with
densities of shifted steps.

<a id="unique-quartets-derivation"></a>
## Coulomb and exchange matrices from unique quartets

M23, part 2, proposed on 2027-01-02. What follows uses only that the basis is cut into disjoint, numbered blocks; they are the shells here. $A$ is symmetric.

### Weights

Let $\mathcal G$ be the group of the eight permutations of [`ERI-EQ-005`](../../formulation/integrals/molecular-integrals.md#eri-eq-005), acting on quartets $x$ of shells, and $v(x)$ any quantity of a quartet, for example its contribution to a matrix. An image $y$ of $x$ is met by $8/m_x$ of the eight permutations, where $m_x$ is the number of distinct images ([`RSP-EQ-123`](../gradients/correlated-gradients.md#rsp-eq-123)), since the permutations that leave $x$ unchanged form a subgroup. Each ordered quartet is the image of exactly one canonical quartet, so

<a id="scf-eq-114"></a>
**Equation `SCF-EQ-114`**

$$
\sum_{x\ \mathrm{ordered}}v(x)=\sum_{x\ \mathrm{canonical}}\frac{m_x}8\sum_{\pi\in\mathcal G}v(\pi x) .
$$

Nothing is assumed about equal shells: the same quartet can occur more than once among its eight images, and the weight corrects for it.

*Coulomb.* In [`SCF-EQ-001`](../../formulation/scf/hartree-fock.md#scf-eq-001) the ordered quartet $(\mathrm{MN}|\mathrm{KL})$ contributes $j_{\mu\nu}=\sum_{\lambda\in\mathrm K,\kappa\in\mathrm L}(\mu\nu|\lambda\kappa)A_{\lambda\kappa}$ to the block $\mathrm{MN}$. Exchange of $\mathrm K$ and $\mathrm L$ gives the same numbers again, since $A$ is symmetric. Exchange of $\mathrm M$ and $\mathrm N$ gives the transposed block at $\mathrm{NM}$. With $j'_{\lambda\kappa}=\sum_{\mu\in\mathrm M,\nu\in\mathrm N}(\mu\nu|\lambda\kappa)A_{\mu\nu}$, and $[b]_{\mathrm{XY}}$ for the matrix with the block $b$ at $\mathrm{XY}$ and zeros elsewhere, the eight contributions are

<a id="scf-eq-115"></a>
**Equation `SCF-EQ-115`**

$$
\sum_{\pi\in\mathcal G}v_J(\pi x)=2\bigl([j]_{\mathrm{MN}}+[j]_{\mathrm{MN}}^T+[j']_{\mathrm{KL}}+[j']_{\mathrm{KL}}^T\bigr) .
$$

*Exchange.* The quartet contributes $\sum_{\nu\in\mathrm N,\kappa\in\mathrm L}(\mu\nu|\lambda\kappa)A_{\nu\kappa}$ to the block $\mathrm{MK}$. The permutations that exchange only inside the pairs give this for the four choices of one shell from each pair; each followed by the exchange of the pairs gives the transpose:

<a id="scf-eq-116"></a>
**Equation `SCF-EQ-116`**

$$
\begin{aligned}
&\sum_{\pi\in\mathcal G}v_K(\pi x)=\sum_{i=1}^4(k_i+k_i^T),\\
&k_1=\Bigl[\sum_{\nu\kappa}(\mu\nu|\lambda\kappa)A_{\nu\kappa}\Bigr]_{\mathrm{MK}},\quad
k_2=\Bigl[\sum_{\mu\kappa}(\mu\nu|\lambda\kappa)A_{\mu\kappa}\Bigr]_{\mathrm{NK}},\quad
k_3=\Bigl[\sum_{\nu\lambda}(\mu\nu|\lambda\kappa)A_{\nu\lambda}\Bigr]_{\mathrm{ML}},\quad
k_4=\Bigl[\sum_{\mu\lambda}(\mu\nu|\lambda\kappa)A_{\mu\lambda}\Bigr]_{\mathrm{NL}} .
\end{aligned}
$$

With the weight of [`SCF-EQ-114`](#scf-eq-114) each term has the factor $\tfrac m8\cdot2=\tfrac m4$ for the Coulomb and $\tfrac m8$ for the exchange matrix, and each term comes with its transpose. Summing the terms and adding the transposed sum once at the end is [`SCF-EQ-007`](../../formulation/scf/hartree-fock.md#scf-eq-007) to [`SCF-EQ-009`](../../formulation/scf/hartree-fock.md#scf-eq-009). [`ROH-EQ-003`](../../formulation/scf/hartree-fock.md#roh-eq-003) is the linearity of $\mathcal K$ with $P^{\alpha}=P^{\beta}+P_{\mathrm o}$.

*A check by hand.* One function: $m=1$, $\bar J=\tfrac14+\tfrac14$ and $\bar K=4\cdot\tfrac18$ of $(11|11)A_{11}$, and twice that is the right value.

For the stored tensor one representative of equal elements stands at all its places. If the block of a diagonal quartet is replaced by the same representatives before the additions, [`SCF-EQ-114`](#scf-eq-114) applies to the stored numbers, which then have the eight permutations exactly. Without this the two paths would sum different numbers.

### Sums with carried errors

Here $t$ are numbers of the type. Add them in any order and any grouping, and carry the errors along: each node of the tree of additions holds a pair $(s,c)$, a leaf $(t,0)$, and two nodes are joined by [`SCF-EQ-010`](../../formulation/scf/hartree-fock.md#scf-eq-010). Under [`SCF-AS-001`](#scf-as-001) and [`SCF-AS-002`](#scf-as-002) the error $q$ of an addition is a number of the type, as for [`SCF-EQ-104`](#scf-eq-104), which is the case of a tree with one branch. Adding the definitions of all $q$ over the tree,

<a id="scf-eq-117"></a>
**Equation `SCF-EQ-117`**

$$
\sum t=s+\sum q .
$$

Let every $t$ pass at most $n$ additions on its way to the root, and let $z=\sum|t|$. The magnitude of a computed sum at a node is at most the sum of $|t|(1+\varepsilon_p)^{i}$ over the leaves below it, $i$ the number of additions passed. An error $q$ is at most $\varepsilon_p$ times the magnitudes of the two numbers added. So the leaf $t$ contributes at most $\varepsilon_p(1+\varepsilon_p)^{i-1}|t|$ to the error of its $i$-th addition, and the sum over $i\le n$ is geometric. In the second components every $q$ passes at most two roundings at each node, its own included. With $g_k=(1+\varepsilon_p)^k-1$

<a id="scf-eq-118"></a>
**Equation `SCF-EQ-118`**

$$
\sum|q|\le g_nz,\qquad\Bigl|c-\sum q\Bigr|\le g_{2n}\sum|q|\le g_{2n}g_nz .
$$

For one element of $\bar J$ or $\bar K$ the leaves are the computed terms of the quartets. Let $y$ be the exact sum of the exact terms and $z_0$ that of the magnitudes $|(\mu\nu|\lambda\kappa)A|$ of their products, each with its power of two. Each product passes at most $r$ roundings inside its term, so the computed terms miss $y$ by at most $g_rz_0$, and their magnitudes add up to at most $(1+\varepsilon_p)^rz_0$. Together with the last rounding of $s+c$

<a id="scf-eq-119"></a>
**Equation `SCF-EQ-119`**

$$
|\mathrm{fl}(s+c)-y|\le\left[(1+\varepsilon_p)^{r+1}(1+g_ng_{2n})-1\right]z_0 .
$$

[`SCF-EQ-009`](../../formulation/scf/hartree-fock.md#scf-eq-009) adds the element and its transposed one with one more rounding. The same weights applied to $|(\mu\nu|\lambda\kappa)|$ and $|A|$ give $z_0+z_0^T=Z$, because these have the same symmetry. This is [`SCF-EQ-011`](../../formulation/scf/hartree-fock.md#scf-eq-011). In the groups a term passes at most as many additions as its group makes to the element, and then at most $n_{\mathrm{gr}}$.

For the plain sums over the stored tensor no product passes more than $K^2$ roundings, its own and those of the additions after the first, which is exact. Their error is at most $g_{K^2}Z$, and the triangle inequality gives [`SCF-EQ-012`](../../formulation/scf/hartree-fock.md#scf-eq-012). The loops with compensation that the stored path uses with symmetry on carry their errors in another way; no bound for them is derived here.

*Workers.* The pair of a group depends on the integrals, $A$ and the quartets of the group. The total is formed from these pairs in the order of their numbers. Neither contains the number of workers or the time at which a group was finished.

<a id="unique-quartets-checks"></a>
### Verification of these transformations

[`verify_direct_fock.py`](../../../tools/symbolic/verify_direct_fock.py) (CTest `symbolic-direct-fock`), in rational arithmetic. Rounding is imitated exactly with few bits.

```text
SCF-TR-007

From: ERI-EQ-005
To: SCF-EQ-114
Assumptions: none
Verification: tools/symbolic/verify_direct_fock.py (all canonical quartets of five shells)
```

```text
SCF-TR-008

From: SCF-EQ-001
To: SCF-EQ-115, SCF-EQ-116, SCF-EQ-007 to SCF-EQ-009, ROH-EQ-003
Assumptions: symmetric A; stored numbers with one representative of equal elements
Verification: tools/symbolic/verify_direct_fock.py (exact, shells of one to three functions,
              every kind of equal shells also alone; controls: eight images for every quartet,
              blocks without the representative)
```

```text
SCF-TR-009

From: SCF-EQ-010
To: SCF-EQ-117, SCF-EQ-118
Assumptions: SCF-AS-001, SCF-AS-002
Verification: tools/symbolic/verify_direct_fock.py (random trees with 4, 8 and 11 bits);
              proved by hand above
```

```text
SCF-TR-010

From: SCF-EQ-118
To: SCF-EQ-119, SCF-EQ-011, SCF-EQ-012
Assumptions: SCF-AS-001, SCF-AS-002; same integrals on both paths
Verification: tools/symbolic/verify_direct_fock.py (six functions, 8, 11 and 24 bits, seven
              groups finished in another order); proved by hand above
```
