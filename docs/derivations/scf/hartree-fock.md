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
| [`ROH-EQ-101`](#roh-eq-101) | Shared rotation component of the derivative | [`ROH-EQ-101`](#roh-eq-101) |
| [`ROH-EQ-102`](#roh-eq-102) | Half-closed-shell exchange coupling translation | [`ROH-EQ-102`](#roh-eq-102) |
| [`UHF-EQ-102`](#uhf-eq-102) | Spin-raising norm as a sum over beta holes | [`UHF-EQ-102`](#uhf-eq-102) |
| [`DII-EQ-101`](#dii-eq-101) | DIIS objective variation | [`DII-EQ-101`](#dii-eq-101) |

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
