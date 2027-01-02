# Hartree–Fock in a finite AO basis

Normative specification for M3. The domain, approved by the owner on
2026-12-11, is a single determinant with real orbitals in the real M2 AO
basis. All energies are in hartree. Use the [system spin counts](../system/molecular-system.md#geo-eq-011),
with $N_{\alpha}\ge N_{\beta}$, and [notation](../notation.md#self-consistent-field-proposed-extensions).
Energy is an expectation value, not a sum of orbital eigenvalues. A solution
is stationary in the retained variational space; it need not minimize the
energy. See the [derivation](../../derivations/scf/hartree-fock.md),
[design](../../design/scf.md) and [verification plan](../../verification/scf.md).
The section on [unique quartets](#unique-quartets) was proposed for M23 on 2027-01-02 and
[reviewed and judged](../../verification/larger-bases.md#review-documents) by AI agents; acceptance by the owner is open. An optional start from [atomic densities](atomic-densities.md)
has a document of its own.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`SCF-EQ-001`](#scf-eq-001) | Core Hamiltonian and Coulomb/exchange contractions | [`SCF-EQ-001`](#scf-eq-001) |
| [`SCF-EQ-002`](#scf-eq-002) | Canonical orthogonalizer and reduced eigenproblem | [`SCF-EQ-002`](#scf-eq-002) |
| [`SCF-EQ-003`](#scf-eq-003) | Occupation density and metric moments | [`SCF-EQ-003`](#scf-eq-003) |
| [`SCF-EQ-004`](#scf-eq-004) | Projected commutator error | [`SCF-EQ-004`](#scf-eq-004) |
| [`RHF-EQ-001`](#rhf-eq-001) | Closed-shell energy and Fock matrix | [`RHF-EQ-001`](#rhf-eq-001) |
| [`RHF-EQ-002`](#rhf-eq-002) | Canonical Roothaan–Hall equations | [`RHF-EQ-002`](#rhf-eq-002) |
| [`UHF-EQ-001`](#uhf-eq-001) | Spin densities and spin Fock matrices | [`UHF-EQ-001`](#uhf-eq-001) |
| [`UHF-EQ-002`](#uhf-eq-002) | Pople–Nesbet equations | [`UHF-EQ-002`](#uhf-eq-002) |
| [`UHF-EQ-003`](#uhf-eq-003) | Spin-density energy components | [`UHF-EQ-003`](#uhf-eq-003) |
| [`UHF-EQ-004`](#uhf-eq-004) | Determinant spin diagnostic | [`UHF-EQ-004`](#uhf-eq-004) |
| [`ROH-EQ-001`](#roh-eq-001) | Nested spin densities | [`ROH-EQ-001`](#roh-eq-001) |
| [`ROH-EQ-002`](#roh-eq-002) | Single Roothaan coupling operator in AO coordinates | [`ROH-EQ-002`](#roh-eq-002) |
| [`DII-EQ-001`](#dii-eq-001) | Affine residual minimization | [`DII-EQ-001`](#dii-eq-001) |
| [`DII-EQ-002`](#dii-eq-002) | Bordered equations and extrapolation | [`DII-EQ-002`](#dii-eq-002) |
| [`SCF-EQ-005`](#scf-eq-005) | Joint convergence criterion | [`SCF-EQ-005`](#scf-eq-005) |
| [`SCF-EQ-006`](#scf-eq-006) | Correction step of a nearly orthonormal frame | [`SCF-EQ-006`](#scf-eq-006) |
| [`SCF-EQ-051`](#scf-eq-051) | Operator with lowered occupied levels | [`SCF-EQ-051`](#scf-eq-051) |
| [`SCF-EQ-007`](#scf-eq-007) | Coulomb additions of one unique quartet of shells | [`SCF-EQ-007`](#scf-eq-007) |
| [`SCF-EQ-008`](#scf-eq-008) | Exchange additions of one unique quartet of shells | [`SCF-EQ-008`](#scf-eq-008) |
| [`SCF-EQ-009`](#scf-eq-009) | Final symmetrization | [`SCF-EQ-009`](#scf-eq-009) |
| [`ROH-EQ-003`](#roh-eq-003) | Exchange matrices of ROHF from the small open-shell density | [`ROH-EQ-003`](#roh-eq-003) |
| [`SCF-EQ-010`](#scf-eq-010) | Sum of two pairs of a sum and its rounding errors | [`SCF-EQ-010`](#scf-eq-010) |
| [`SCF-EQ-011`](#scf-eq-011) | Rounding error of the ordered sums | [`SCF-EQ-011`](#scf-eq-011) |
| [`SCF-EQ-012`](#scf-eq-012) | Difference from the sums over the stored tensor | [`SCF-EQ-012`](#scf-eq-012) |

## Shared definitions

Use the [M2 integrals](../integrals/molecular-integrals.md), including the
negative electron–nuclear potential $V$ and the kinetic matrix $T$.
Their sum is the core Hamiltonian $h$. For a symmetric trial density $A$,
$\mathcal J[A]$ and $\mathcal K[A]$ are the Coulomb and exchange matrices:

<a id="scf-eq-001"></a>
**Equation `SCF-EQ-001`**

$$
h=T+V,\qquad
\mathcal J[A]_{\mu\nu}=\sum_{\lambda}\sum_{\kappa} A_{\lambda\kappa}(\mu\nu|\lambda\kappa),\qquad
\mathcal K[A]_{\mu\nu}=\sum_{\lambda}\sum_{\kappa} A_{\lambda\kappa}(\mu\lambda|\nu\kappa).
$$

Use spatial AO overlap $S=U\operatorname{diag}(s)U^T$ with orthogonal $U$.
Retain the positive eigenvalues $s_j\ge\tau_S$ (the $j$ here labels overlap
eigenmodes, not occupied MOs); $U_{\mathrm r}$ contains the corresponding
columns and $s_{\mathrm r}$ the corresponding eigenvalues. Numerical
admissibility, approved by the owner on 2026-12-11, is specified in the [design](../../design/scf.md#thresholds).

<a id="scf-eq-002"></a>
**Equation `SCF-EQ-002`**

$$
X=U_{\mathrm r}\operatorname{diag}(s_{\mathrm r}^{-1/2}),\quad X^TSX=I,\quad
\widetilde F=X^TFX,\quad \widetilde F\widetilde C=\widetilde C\operatorname{diag}(\epsilon),\quad C=X\widetilde C.
$$

Here $F$ is a symmetric AO operator, $\widetilde C$ its orthonormal
retained-coordinate eigenvectors, and $\epsilon$ the corresponding
orbital energies. $C$ has $K$ AO rows and $K_{\mathrm r}$ retained columns.
For a diagonal occupation matrix
$n$, the associated density and its metric identities are

<a id="scf-eq-003"></a>
**Equation `SCF-EQ-003`**

$$
\widetilde D=\widetilde C n\widetilde C^T,\quad D=X\widetilde D X^T,\quad
\operatorname{Tr}(DS)=\operatorname{Tr}(n),\quad DSD=Cn^2C^T.
$$

In particular $P^\sigma SP^\sigma=P^\sigma$ and $PSP=2P$ for RHF. The ROHF
spin sum does not obey either idempotency identity in general. The error used
in convergence and extrapolation is

<a id="scf-eq-004"></a>
**Equation `SCF-EQ-004`**

$$
\mathcal E(F,D)=X^T(FDS-SDF)X=\widetilde F\widetilde D-\widetilde D\widetilde F.
$$

With full rank this vanishes exactly when the AO commutator vanishes. With
rank reduction only the projected equation is required. In its associated MO
basis the error entry is $(n_q-n_p)(C^TFC)_{pq}$.

<a id="correction-of-a-stored-frame"></a>
### Correction of a stored frame

[`SCF-EQ-002`](#scf-eq-002) is the exact definition of $X$. Stored columns
satisfy $X^TSX=I$ only nearly. Let $\Delta_X$ be the defect of any real
$K\times K_{\mathrm r}$ matrix $X$. One correction step gives $X'$ with

<a id="scf-eq-006"></a>
**Equation `SCF-EQ-006`**

$$
\Delta_X=X^TSX-I,\qquad X'=X\left(I-\tfrac12\Delta_X\right),\qquad
\Delta_{X'}=(X')^TSX'-I=-\tfrac34\Delta_X^2+\tfrac14\Delta_X^3.
$$

This is exact for symmetric $S$. $X'$ spans the same space as $X$ whenever
$I-\tfrac12\Delta_X$ is invertible, for which $\|\Delta_X\|_2<2$ suffices.
For $\|\Delta_X\|_2<1$ the step reduces a nonzero defect. After finitely many steps $X'$ is in general still an
**approximation** of an orthonormal frame, with the defect stated above. The Hartree–Fock equations keep their form
only under a change from one exactly orthonormal frame of the retained space to another, by an orthogonal matrix on the right;
[`SCF-EQ-002`](#scf-eq-002) chooses one of these frames. Rounding
errors are treated in the [derivation](../../derivations/scf/hartree-fock.md#rounding-errors-of-the-retained-frame);
the limits for refusing a frame belong to the [design](../../design/linear-algebra.md#metric-orthonormality).

## RHF

The singlet paired determinant has $P=2C_{\mathrm c}C_{\mathrm c}^T$ per
[`NOT-EQ-017`](../notation.md#not-eq-017), with $N/2$ occupied spatial orbitals.
Let $G$ be the two-electron contribution to the RHF Fock matrix $F$,
$E_1$ the one-electron energy, $E_2$ the two-electron energy and
$E_{\mathrm{nuc}}$ the nuclear repulsion.

<a id="rhf-eq-001"></a>
**Equation `RHF-EQ-001`**

$$
G=\mathcal J[P]-\tfrac12\mathcal K[P],\quad F=h+G,\qquad
E_1=\operatorname{Tr}(Ph),\quad E_2=\tfrac12\operatorname{Tr}(PG),\quad E=E_1+E_2+E_{\mathrm{nuc}}.
$$

<a id="rhf-eq-002"></a>
**Equation `RHF-EQ-002`**

$$
C^TSC=I,\qquad X^T(FC-SC\operatorname{diag}(\epsilon))=0.
$$

The residual is $\mathcal E(F,P)$.

## UHF

<a id="uhf-eq-001"></a>
**Equation `UHF-EQ-001`**

$$
P^{\sigma}=C^{\sigma}_{\mathrm{occ}}(C^{\sigma}_{\mathrm{occ}})^T,\quad P=P^{\alpha}+P^{\beta},\quad
F^{\sigma}=h+\mathcal J[P]-\mathcal K[P^{\sigma}].
$$

Each spin density counts $N_{\sigma}$. The spin blocks obey

<a id="uhf-eq-002"></a>
**Equation `UHF-EQ-002`**

$$
(C^{\sigma})^TSC^{\sigma}=I,\qquad X^T(F^{\sigma}C^{\sigma}-SC^{\sigma}\operatorname{diag}(\epsilon^{\sigma}))=0.
$$

Use independent alpha and beta residuals, concatenated without cancellation
or relative spin weighting, as approved by the owner on 2026-12-11. Both
methods with two spin densities
(UHF and ROHF) use

<a id="uhf-eq-003"></a>
**Equation `UHF-EQ-003`**

$$
E_1=\operatorname{Tr}(Ph),\qquad
E_2=\tfrac12\operatorname{Tr}(P\mathcal J[P])-\tfrac12\sum_{\sigma}\operatorname{Tr}(P^{\sigma}\mathcal K[P^{\sigma}]),\quad E=E_1+E_2+E_{\mathrm{nuc}}.
$$

<a id="uhf-eq-004"></a>
**Equation `UHF-EQ-004`**

$$
\langle\hat{\mathcal S}^2\rangle=\mathcal M_S(\mathcal M_S+1)+N_{\beta}-\|(C^{\alpha}_{\mathrm{occ}})^T S C^{\beta}_{\mathrm{occ}}\|_{\mathrm F}^2,\qquad
\mathcal M_S=(N_{\alpha}-N_{\beta})/2.
$$

The norm is Frobenius. For UHF, the input multiplicity fixes the spin
projection, not a guarantee of a total-spin eigenstate.

## ROHF

Adopt the single-operator algebra of [Roothaan (1960)](../../references/bibliography.md#roothaan-1960),
Eq. (36) at the half-closed-shell weights of Sec. 5, and its orbital-energy
convention in Eqs. (37)–(38). The source example uses complete degenerate
sets and parallel spins. M3 derives stationarity for any nested parallel-spin
determinant, without a spatial symmetry assumption. It does not adopt the
source's two-operator energies or claims about symmetry minima. The
[iteration rules](../../design/scf.md#iteration-and-final-orbitals) specify
root selection separately. The common orthonormal orbitals have $N_{\beta}$
closed, $N_{\alpha}-N_{\beta}$ open (alpha only), and $K_{\mathrm r}-N_{\alpha}$
virtual columns. There are no ensemble occupations.

<a id="roh-eq-001"></a>
**Equation `ROH-EQ-001`**

$$
P_{\mathrm c}=C_{\mathrm c}C_{\mathrm c}^T,\quad P_{\mathrm o}=C_{\mathrm o}C_{\mathrm o}^T,\quad
P^{\alpha}=P_{\mathrm c}+P_{\mathrm o},\quad P^{\beta}=P_{\mathrm c},\quad P=2P_{\mathrm c}+P_{\mathrm o}.
$$

<a id="roh-eq-002"></a>
**Equation `ROH-EQ-002`**

$$
B=\mathcal K[P_{\mathrm o}],\quad W=P_{\mathrm c}+\tfrac12P_{\mathrm o},\qquad
F_{\mathrm R}=\tfrac12(F^{\alpha}+F^{\beta})+SWB+BWS-B.
$$

Use $\mathcal E(F_{\mathrm R},P)$. In the common MO basis the closed–open,
closed–virtual and open–virtual blocks of $F_{\mathrm R}$ are respectively
those of $F^{\beta}$, $(F^{\alpha}+F^{\beta})/2$ and $F^{\alpha}$. This
commutator tests all independent variational conditions, not two independent
spin commutators. Canonicalize separately within occupation classes when
reporting the eigenvalues of this operator. The occupied values use the
Roothaan (1960) convention. The virtual values complete that spectrum using
the virtual block of the same operator, not a separate source convention.
These eigenvalues are neither unique ROHF observables nor an energy formula. In-class
rotations leave both densities and energy unchanged. The spin diagnostic
reduces to $\mathcal M_S(\mathcal M_S+1)$ by nesting. With no open columns the
operator reduces to RHF.

## DIIS and convergence

For each iteration store physical projected Fock matrix/matrices and the
corresponding residual entries in one fixed orthonormal frame. For UHF use
one coefficient vector for both spins. The $m$ trial vectors are indexed by
history positions $j,k$ (not MO labels). Norms and Gram products count all
entries of each residual, including both triangles.

<a id="dii-eq-001"></a>
**Equation `DII-EQ-001`**

$$
\min_{\boldsymbol c}\left\|\sum_{j=1}^m c_j e_j\right\|_2^2,\quad
\mathbf 1^T\boldsymbol c=1,\qquad H_{jk}=e_j^T e_k.
$$

<a id="dii-eq-002"></a>
**Equation `DII-EQ-002`**

$$
\begin{pmatrix}H&\mathbf 1\\\mathbf 1^T&0\end{pmatrix}
\begin{pmatrix}\boldsymbol c\\\ell\end{pmatrix}=\begin{pmatrix}0\\1\end{pmatrix},\qquad
\widetilde F_{\mathrm{trial}}=\sum_{j=1}^m c_j\widetilde F_j.
$$

Convergence uses physical (unextrapolated) quantities from the same iterate;
$t$ is the iteration count, not an integral index. The thresholds $\tau_E$
and $\tau_g$ are for energy change and orbital gradient, respectively.
The indices $u,v$ label rows and columns in the fixed retained frame, not
individual MOs.

<a id="scf-eq-005"></a>
**Equation `SCF-EQ-005`**

$$
|E_t-E_{t-1}|<\tau_E,\qquad \max_{\text{blocks},u,v}|\mathcal E_{t,uv}|<\tau_g.
$$

<a id="level-shift"></a>
## Lowered occupied levels

Added on 2027-01-02 for the third start of the [`nddo` module](../../design/nddo.md#starts); the solver of the `scf` module does not use it.
For one determinant with spin densities (RHF: $\widetilde D^{\alpha}=\widetilde D^{\beta}=\tfrac12\widetilde D$) a step without extrapolation
may take the next orbitals from

<a id="scf-eq-051"></a>
**Equation `SCF-EQ-051`**

$$
\widetilde F^{\sigma}_{\eta}=\widetilde F^{\sigma}-\eta\widetilde D^{\sigma},\qquad \eta\ge0 .
$$

$\eta$ is an energy. The commutator with $\widetilde D^{\sigma}$ is that of $\widetilde F^{\sigma}$, so the stationary determinants
are the same for every $\eta$. At such a determinant the occupied levels are lower by $\eta$ and the empty ones are unchanged. The energy falls if $\eta$ is above the bound $q$ and the step changes the density ([`SCF-EQ-151`](../../derivations/scf/hartree-fock.md#scf-eq-151)). The 3 eV shift in `nddo` has not been shown to be above $q$. Occupying the
lowest levels of the shifted operator allows a fixed point with an occupied level above an empty one by less than $\eta$. So the result is a start
for the iteration without a shift and no result of its own.

<a id="unique-quartets"></a>
## Coulomb and exchange matrices from unique quartets

M23, part 2, proposed. Both matrices of [`SCF-EQ-001`](#scf-eq-001) from integrals that are evaluated when they are needed and not stored. **Every** quartet is evaluated; nothing is left out.
This is a second path beside the sums over the stored tensor, which stay as they are. The [derivation](../../derivations/scf/hartree-fock.md#unique-quartets-derivation) and the [notation](../notation.md#m23-notation) belong to it.

### Additions of one quartet

Let shells be numbered and a quartet $(\mathrm{MN}|\mathrm{KL})$ be canonical in the order of [`RSP-EQ-025`](../gradients/correlated-gradients.md#rsp-eq-025), with the number $m=m_{\mathrm{MNKL}}$ of its distinct images given there; $m$ is 8, 4, 2 or 1. $A$ is a **symmetric** matrix. Starting from $\bar J=\bar K=0$, every canonical quartet adds, for all $\mu\in\mathrm M$, $\nu\in\mathrm N$, $\lambda\in\mathrm K$, $\kappa\in\mathrm L$,

<a id="scf-eq-007"></a>
**Equation `SCF-EQ-007`**

$$
\bar J_{\mu\nu}\leftarrow\bar J_{\mu\nu}+\tfrac m4\sum_{\lambda\in\mathrm K}\sum_{\kappa\in\mathrm L}(\mu\nu|\lambda\kappa)A_{\lambda\kappa},\qquad
\bar J_{\lambda\kappa}\leftarrow\bar J_{\lambda\kappa}+\tfrac m4\sum_{\mu\in\mathrm M}\sum_{\nu\in\mathrm N}(\mu\nu|\lambda\kappa)A_{\mu\nu},
$$

<a id="scf-eq-008"></a>
**Equation `SCF-EQ-008`**

$$
\begin{aligned}
\bar K_{\mu\lambda}&\leftarrow\bar K_{\mu\lambda}+\tfrac m8\sum_{\nu\in\mathrm N}\sum_{\kappa\in\mathrm L}(\mu\nu|\lambda\kappa)A_{\nu\kappa},&\quad
\bar K_{\nu\lambda}&\leftarrow\bar K_{\nu\lambda}+\tfrac m8\sum_{\mu\in\mathrm M}\sum_{\kappa\in\mathrm L}(\mu\nu|\lambda\kappa)A_{\mu\kappa},\\
\bar K_{\mu\kappa}&\leftarrow\bar K_{\mu\kappa}+\tfrac m8\sum_{\nu\in\mathrm N}\sum_{\lambda\in\mathrm K}(\mu\nu|\lambda\kappa)A_{\nu\lambda},&\quad
\bar K_{\nu\kappa}&\leftarrow\bar K_{\nu\kappa}+\tfrac m8\sum_{\mu\in\mathrm M}\sum_{\lambda\in\mathrm K}(\mu\nu|\lambda\kappa)A_{\mu\lambda} .
\end{aligned}
$$

All additions are made also if shells are equal; two of them then fall on the same elements. After the last quartet

<a id="scf-eq-009"></a>
**Equation `SCF-EQ-009`**

$$
\mathcal J[A]=\bar J+\bar J^T,\qquad\mathcal K[A]=\bar K+\bar K^T .
$$

The factors $\tfrac m4$ and $\tfrac m8$ are powers of two and cause no rounding. In a block with $\mathrm M=\mathrm N$, $\mathrm K=\mathrm L$ or $(\mathrm{MN})=(\mathrm{KL})$ elements that are equal by [`ERI-EQ-005`](../integrals/molecular-integrals.md#eri-eq-005) are calculated separately and can differ in the last digits. They are first replaced by the one representative that the [stored tensor](../../design/integrals.md#evaluation-order) takes, so that each integral has the same bits on both paths.

### Matrices of each method

| Method | Argument of $\mathcal J$ | Arguments of $\mathcal K$ | Use |
| --- | --- | --- | --- |
| RHF; [`ATD-EQ-009`](atomic-densities.md#atd-eq-009) for every method | $P$; $P_0$ | $P$; $P_0$ | $G=\mathcal J-\tfrac12\mathcal K$, [`RHF-EQ-001`](#rhf-eq-001) |
| UHF | $P$ | $P^{\alpha}$, $P^{\beta}$ | [`UHF-EQ-001`](#uhf-eq-001), [`UHF-EQ-003`](#uhf-eq-003) |
| ROHF | $P$ | $P^{\beta}$, $P_{\mathrm o}$ | $F^{\alpha}$, $F^{\beta}$ and [`ROH-EQ-002`](#roh-eq-002) |

For ROHF, $\mathcal K$ being linear,

<a id="roh-eq-003"></a>
**Equation `ROH-EQ-003`**

$$
\mathcal K[P^{\alpha}]=\mathcal K[P^{\beta}]+\mathcal K[P_{\mathrm o}],\qquad B=\mathcal K[P_{\mathrm o}] .
$$

The matrix of the open shell is summed itself. The difference $\mathcal K[P^{\alpha}]-\mathcal K[P^{\beta}]$ is the same in exact arithmetic but carries the absolute error of two large matrices.

<a id="ordered-sums"></a>
### Ordered sums

The result must not depend on how many workers evaluate the quartets. The canonical quartets are cut into $n_{\mathrm{gr}}$ consecutive groups by a rule that knows the basis only. Each element of $\bar J$ and $\bar K$ is summed as a pair of numbers of the type, the sum and its collected rounding errors, by

<a id="scf-eq-010"></a>
**Equation `SCF-EQ-010`**

$$
(s,c)\oplus(s',c')=\bigl(s'',\ \mathrm{fl}(\mathrm{fl}(c+q)+c')\bigr),\qquad s''=\mathrm{fl}(s+s'),\qquad q=s+s'-s'' .
$$

- *In a group* the additions are $(s,c)\oplus(t,0)$ from $(0,0)$, for the rounded terms $t$ of [`SCF-EQ-007`](#scf-eq-007) and [`SCF-EQ-008`](#scf-eq-008) in a fixed order.
- *Over the groups* the pairs are added to the total, from $(0,0)$, in the order of the **numbers of the groups**, not in the order in which they are finished.
- At the end $\bar J$ and $\bar K$ are $\mathrm{fl}(s+c)$, and [`SCF-EQ-009`](#scf-eq-009) is one more addition.

$q$ is a number of the type and is found without error. Every number depends on the integrals, on $A$ and on the cuts, and on nothing else: **the same bits for every number of workers.** The cuts are part of the specification, because the bits depend on them; the rule belongs to the design. The matrices are exactly symmetric.

<a id="ordered-sums-rounding"></a>
### Rounding

Let $\varepsilon=\varepsilon_p$, $g_k=(1+\varepsilon)^k-1$, and let $Z$ be the sum of the magnitudes, $Z_{\mu\nu}=\sum_{\lambda\kappa}|A_{\lambda\kappa}||(\mu\nu|\lambda\kappa)|$ for $\mathcal J$ and $\sum_{\lambda\kappa}|A_{\lambda\kappa}||(\mu\lambda|\nu\kappa)|$ for $\mathcal K$. Let $r$ be the largest number of roundings in one term $t$, one if every product is added by itself and at most the number of its products if $t$ is a plain sum of them, and $n$ the largest number of terms that a group adds to one element, plus $n_{\mathrm{gr}}$. For the computed $\mathrm{fl}(\mathcal J)$, and likewise for $\mathcal K$,

<a id="scf-eq-011"></a>
**Equation `SCF-EQ-011`**

$$
|\mathrm{fl}(\mathcal J[A])-\mathcal J[A]|_{\mu\nu}\le\left[(1+\varepsilon)^{r+2}(1+g_ng_{2n})-1\right]Z_{\mu\nu} .
$$

To first order this is $(r+2)\varepsilon Z_{\mu\nu}$, whatever the number of quartets is. Here $\mathcal J[A]$ is the exact sum with the **rounded** integrals; their own errors are not part of it.
The plain sums over the stored tensor pass each of the $K^2$ products through at most $K^2$ roundings. The two paths therefore differ by at most

<a id="scf-eq-012"></a>
**Equation `SCF-EQ-012`**

$$
|\mathrm{fl}(\mathcal J[A])-\mathrm{fl}_{\mathrm{stored}}(\mathcal J[A])|_{\mu\nu}\le\left[(1+\varepsilon)^{r+2}(1+g_ng_{2n})-1+g_{K^2}\right]Z_{\mu\nu} .
$$

*Conditions:* [`SCF-AS-001`](../../derivations/scf/hartree-fock.md#scf-as-001) and [`SCF-AS-002`](../../derivations/scf/hartree-fock.md#scf-as-002), that is rounding to nearest and no loss by overflow or underflow; the same bits of all integrals; an exactly symmetric $A$; the stored sums without compensation, as they are with symmetry off. Each further addition, as in $\mathcal J-\tfrac12\mathcal K$ or [`ROH-EQ-003`](#roh-eq-003), raises the power of $1+\varepsilon$ by one, with the sum of the two $Z$. For ROHF the statement holds for $\mathcal K[P^{\beta}]$ and $\mathcal K[P_{\mathrm o}]$ each, and a comparison for RHF says nothing about them.
The bound is far above what is seen, as usual for sums. Last digits of $F$, hence steps and in difficult cases the state that is reached, can differ between the two paths.
