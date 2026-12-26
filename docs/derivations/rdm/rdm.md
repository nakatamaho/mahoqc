# Reduced density matrices of CI wave functions: derivations

M8, independent derivation, accepted by the owner on 2026-12-23. See the
[working notes](../../notes/rdm/m8-rdm-notes.md), the
[notation](../../formulation/notation.md#rdm-notation), the
[normative results](../../formulation/rdm/rdm.md), the
[design](../../design/rdm.md) and the
[verification plan](../../verification/rdm.md). External equation numbers
belong to their sources and are not MahoQC identifiers.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`RDM-EQ-101`](#rdm-eq-101) | Adjoint of the annihilation product | [`RDM-EQ-001`](../../formulation/rdm/rdm.md#rdm-eq-001) |
| [`RDM-EQ-102`](#rdm-eq-102) | Phase of an annihilation vector | [`RDM-EQ-004`](../../formulation/rdm/rdm.md#rdm-eq-004) |
| [`RDM-EQ-103`](#rdm-eq-103) | Insertion of a number operator | [`RDM-EQ-007`](../../formulation/rdm/rdm.md#rdm-eq-007) |
| [`RDM-EQ-104`](#rdm-eq-104) | Invariance over spin projections | [`RDM-EQ-008`](../../formulation/rdm/rdm.md#rdm-eq-008) |
| [`RDM-EQ-105`](#rdm-eq-105) | Normal order of the two-body operator | [`RDM-EQ-010`](../../formulation/rdm/rdm.md#rdm-eq-010) |
| [`RDM-EQ-106`](#rdm-eq-106) | Spin ladder product | [`RDM-EQ-011`](../../formulation/rdm/rdm.md#rdm-eq-011) |
| [`RDM-EQ-107`](#rdm-eq-107) | Product of one-body operators | [`RDM-EQ-012`](../../formulation/rdm/rdm.md#rdm-eq-012) |
| [`RDM-EQ-108`](#rdm-eq-108) | Contractions of two pairs | [`RDM-EQ-108`](#rdm-eq-108) |
| [`RDM-EQ-109`](#rdm-eq-109) | Products of the Hamiltonian parts | [`RDM-EQ-013`](../../formulation/rdm/rdm.md#rdm-eq-013) |
| [`RDM-EQ-110`](#rdm-eq-110) | Overlap for one determinant | [`RDM-EQ-014`](../../formulation/rdm/rdm.md#rdm-eq-014) |
| [`RDM-EQ-111`](#rdm-eq-111) | Separation of the inactive orbitals | [`RDM-EQ-015`](../../formulation/rdm/rdm.md#rdm-eq-015) |
| [`RDM-EQ-112`](#rdm-eq-112) | Pair operators for Q and G | [`RDM-EQ-017`](../../formulation/rdm/rdm.md#rdm-eq-017) |
| [`RDM-EQ-113`](#rdm-eq-113) | Cancellation of the uncontracted terms | [`RDM-EQ-113`](#rdm-eq-113) |
| [`RDM-EQ-114`](#rdm-eq-114) | Positivity of the symmetrized products | [`RDM-EQ-019`](../../formulation/rdm/rdm.md#rdm-eq-019) |
| [`RDM-EQ-115`](#rdm-eq-115) | Products for T2 | [`RDM-EQ-020`](../../formulation/rdm/rdm.md#rdm-eq-020) |
| [`RDM-EQ-116`](#rdm-eq-116) | Border of T2' | [`RDM-EQ-021`](../../formulation/rdm/rdm.md#rdm-eq-021) |
| [`RDM-EQ-117`](#rdm-eq-117) | Difference of Gram elements | [`RDM-EQ-023`](../../formulation/rdm/rdm.md#rdm-eq-023) |
| [`RDM-EQ-118`](#rdm-eq-118) | Recursion of the tuple position | [`RDM-EQ-024`](../../formulation/rdm/rdm.md#rdm-eq-024) |

<a id="assumptions"></a>
## Assumptions

**RDM-AS-001.** The states are normalized, have fixed $N_{\alpha}$ and
$N_{\beta}$ over one orthonormal set of active orbitals used for both spins,
and are finite expansions [`DET-EQ-001`](../../formulation/ci/ci.md#det-eq-001).
Nothing else is assumed about the determinant set. Coefficients may be complex.

**RDM-AS-002.** Where labels are used,
[CI-AS-002](../ci/ci.md#assumptions) holds.

**RDM-AS-003.** For the statements on multiplets the state is an exact
eigenfunction of $\hat{\mathcal S}^2$.

The starting definitions are [`NOT-EQ-008`](../../formulation/notation.md#not-eq-008)–[`NOT-EQ-012`](../../formulation/notation.md#not-eq-012).

## Gram form and its string representation

The adjoint of $a_{P_k}\cdots a_{P_1}$ is
$a_{P_1}^{\dagger}\cdots a_{P_k}^{\dagger}$, so the creation product of
[`NOT-EQ-011`](../../formulation/notation.md#not-eq-011) can act on the bra:

<a id="rdm-eq-101"></a>
**Equation `RDM-EQ-101`**

$$
\langle\Psi^{0}|a_{P_1}^{\dagger}\cdots a_{P_k}^{\dagger}\,a_{Q_k}\cdots a_{Q_1}|\Psi^{1}\rangle
=\left(a_{P_k}\cdots a_{P_1}\Psi^{0},\,a_{Q_k}\cdots a_{Q_1}\Psi^{1}\right)
=\langle\eta^{0}_{\mathbf P}|\eta^{1}_{\mathbf Q}\rangle .
$$

Consequences used in [`RDM-EQ-002`](../../formulation/rdm/rdm.md#rdm-eq-002),
[`RDM-EQ-003`](../../formulation/rdm/rdm.md#rdm-eq-003) and
[`RDM-EQ-005`](../../formulation/rdm/rdm.md#rdm-eq-005): the two vectors must have
equal electron counts per spin and equal labels to overlap; annihilators
anticommute, so a permutation gives its sign and a repeated index zero;
exchanging bra and ket conjugates; more annihilators of one spin than
electrons give zero. For the label rule, $\eta_{\mathbf Q}$ has label
$\Gamma^{1}\otimes\Gamma(\mathbf Q)$ because every label is its own inverse.

For the coefficients take a canonical tuple $\mathbf Q=(A,B)$ and a determinant
$|K_{\alpha}\cup A,K_{\beta}\cup B\rangle$. The lowest index of $A$ acts first.
When the $j$-th orbital $p_j\in A$ is annihilated, all lower members of $A$
are already gone, so the operator passes exactly the $|\{r\in K_{\alpha}:r<p_j\}|$
electrons of $K_{\alpha}$ below it. Each beta annihilator passes all
$N_{\alpha}-k_{\alpha}$ remaining alpha electrons and the electrons of
$K_{\beta}$ below it. Therefore

<a id="rdm-eq-102"></a>
**Equation `RDM-EQ-102`**

$$
\langle K_{\alpha}K_{\beta}|\eta_{(A,B)}\rangle=(-1)^{k_{\beta}(N_{\alpha}-k_{\alpha})}\,(-1)^{\nu(K_{\alpha},A)+\nu(K_{\beta},B)}\,c_{K_{\alpha}\cup A,K_{\beta}\cup B}.
$$

The first factor is the same for every row and column of a spin block and
cancels in the inner product, which gives
[`RDM-EQ-004`](../../formulation/rdm/rdm.md#rdm-eq-004). A coefficient outside
$\mathcal D$ is zero by definition of the state. $\eta_{\mathbf Q}$ lies in the
complete space of $N-k$ electrons, never in a truncated one, which is why the
sum over $K$ must not be restricted by a model rule.

## Traces, contractions and spin sums

Place $a_{R}^{\dagger}a_{R}$ inside the string of a $(k-1)$-particle
operator, after the creators and before the annihilators, and sum over the
orbitals of one spin. The sum is the number operator $\hat N_{\sigma}$ acting on
$\eta_{\mathbf Q}$, which holds $N_{\sigma}-k_{\sigma}(\mathbf Q)$ electrons of that spin:

<a id="rdm-eq-103"></a>
**Equation `RDM-EQ-103`**

$$
\sum_{r}{}^{(k)}\Gamma^{\mathbf P,r\sigma}_{\mathbf Q,r\sigma}=\langle\eta^{0}_{\mathbf P}|\hat N_{\sigma}|\eta^{1}_{\mathbf Q}\rangle=(N_{\sigma}-k_{\sigma}(\mathbf Q))\,\langle\eta^{0}_{\mathbf P}|\eta^{1}_{\mathbf Q}\rangle .
$$

Repeating it down to order zero gives $N_{\sigma}!/(N_{\sigma}-k_{\sigma})!$ per spin
for ordered tuples; each canonical tuple occurs $k_{\alpha}!\,k_{\beta}!$ times
among those of fixed spin pattern, which gives
[`RDM-EQ-006`](../../formulation/rdm/rdm.md#rdm-eq-006).

The operator of [`RDM-EQ-008`](../../formulation/rdm/rdm.md#rdm-eq-008),
$\hat D=\sum_{\sigma_1\cdots}a_{p_1\sigma_1}^{\dagger}\cdots a_{q_1\sigma_1}$, pairs
every creator with an annihilator of the same summed spin and is invariant
under rotations of spin space, so it commutes with $\hat{\mathcal S}_{\pm}$ and
$\hat{\mathcal S}^2$. With $\Psi_{\mathcal M-1}=\hat{\mathcal S}_-\Psi_{\mathcal M}/\lVert\hat{\mathcal S}_-\Psi_{\mathcal M}\rVert$,

<a id="rdm-eq-104"></a>
**Equation `RDM-EQ-104`**

$$
\langle\Psi_{\mathcal M-1}|\hat D|\Psi_{\mathcal M-1}\rangle=\frac{\langle\Psi_{\mathcal M}|\hat{\mathcal S}_+\hat{\mathcal S}_-\hat D|\Psi_{\mathcal M}\rangle}{\langle\Psi_{\mathcal M}|\hat{\mathcal S}_+\hat{\mathcal S}_-|\Psi_{\mathcal M}\rangle}=\langle\Psi_{\mathcal M}|\hat D|\Psi_{\mathcal M}\rangle,
$$

because $\Psi_{\mathcal M}$ is an eigenfunction of $\hat{\mathcal S}_+\hat{\mathcal S}_-$. The
same commutation makes $\hat D$ vanish between different total spins. For
$\mathcal M_S=0$ let $\hat F$ exchange the spin of every operator,
$\hat Fa_{p\alpha}\hat F^{-1}=a_{p\beta}$ and conversely, with
$\hat F|\mathrm{vac}\rangle=|\mathrm{vac}\rangle$. $\hat F$ is unitary and maps a pure-spin
state of zero projection to $\pm$ itself ([`SPN-EQ-106`](../ci/ci.md#spn-eq-106));
the sign occurs twice, which gives [`RDM-EQ-009`](../../formulation/rdm/rdm.md#rdm-eq-009).

## Energy, spin and squares

The two-body operator of [`CI-EQ-003`](../../formulation/ci/ci.md#ci-eq-003) is
normal ordered by one anticommutation:

<a id="rdm-eq-105"></a>
**Equation `RDM-EQ-105`**

$$
\hat E_{pq}\hat E_{rs}-\delta_{qr}\hat E_{ps}=\sum_{\sigma\tau}a_{p\sigma}^{\dagger}a_{r\tau}^{\dagger}a_{s\tau}a_{q\sigma},\qquad
\langle\hat E_{pq}\hat E_{rs}-\delta_{qr}\hat E_{ps}\rangle=\bar\Gamma^{pr}_{qs}.
$$

The integral $(pq|rs)$ therefore meets upper indices $p,r$ and lower indices
$q,s$. The result is an expectation value and holds in any CI space, converged
or not.

For the spin use $\hat{\mathcal S}^2=\hat{\mathcal S}_z^2+\tfrac12(\hat{\mathcal S}_+\hat{\mathcal S}_-+\hat{\mathcal S}_-\hat{\mathcal S}_+)$
and move the annihilator of the first factor to the right:

<a id="rdm-eq-106"></a>
**Equation `RDM-EQ-106`**

$$
\hat{\mathcal S}_+\hat{\mathcal S}_-=\sum_{pq}a_{p\alpha}^{\dagger}a_{p\beta}a_{q\beta}^{\dagger}a_{q\alpha}=\hat N_{\alpha}-\sum_{pq}a_{p\alpha}^{\dagger}a_{q\beta}^{\dagger}a_{p\beta}a_{q\alpha}.
$$

$\hat{\mathcal S}_-\hat{\mathcal S}_+$ gives $\hat N_{\beta}$ and the same double sum with $p$ and
$q$ exchanged; their mean is the first form of
[`RDM-EQ-011`](../../formulation/rdm/rdm.md#rdm-eq-011). For the second, split
$\sum_{pq}\bar\Gamma^{pq}_{qp}$ by spins. Equal spins give, by antisymmetry and the
trace, $-N_{\sigma}(N_{\sigma}-1)$; the two mixed parts are each the sum above. Insert
$N_{\alpha}^2+N_{\beta}^2=N^2/2+2\mathcal M_S^2$ and solve for the mixed part.

For two one-body operators,

<a id="rdm-eq-107"></a>
**Equation `RDM-EQ-107`**

$$
\hat E_{qp}\hat E_{rs}=\delta_{pr}\hat E_{qs}+\sum_{\sigma\tau}a_{q\sigma}^{\dagger}a_{r\tau}^{\dagger}a_{s\tau}a_{p\sigma},\qquad
\hat A^{\dagger}=\sum_{pq}A_{pq}^{\ast}\hat E_{qp},
$$

whose expectation value is [`RDM-EQ-012`](../../formulation/rdm/rdm.md#rdm-eq-012).

For $\hat H'^2$ write $\hat H'=\hat f+\hat w$, $\hat f=\sum f_{PQ}a_P^{\dagger}a_Q$,
$\hat w=\tfrac14\sum w^{PQ}_{RS}a_P^{\dagger}a_Q^{\dagger}a_Sa_R$. Only annihilators of the
left factor can contract with creators of the right factor:

<a id="rdm-eq-108"></a>
**Equation `RDM-EQ-108`**

$$
\begin{aligned}
a_Sa_Ra_T^{\dagger}a_U^{\dagger}={}&a_T^{\dagger}a_U^{\dagger}a_Sa_R-\delta_{RT}a_U^{\dagger}a_S+\delta_{RU}a_T^{\dagger}a_S+\delta_{ST}a_U^{\dagger}a_R-\delta_{SU}a_T^{\dagger}a_R\\
&+\delta_{RT}\delta_{SU}-\delta_{RU}\delta_{ST}.
\end{aligned}
$$

The four single contractions are equal after renaming, by the antisymmetry of
$w$, and so are the two double ones. In the single contraction
$a_P^{\dagger}a_Q^{\dagger}a_U^{\dagger}a_Sa_Wa_V$ has the lower tuple $(V,W,S)$. The
mixed products are $\hat f\hat w$, with two equal contractions, and its adjoint. Together,

<a id="rdm-eq-109"></a>
**Equation `RDM-EQ-109`**

$$
\begin{aligned}
\langle\hat w^2\rangle={}&\tfrac1{16}\sum w^{PQ}_{RS}w^{TU}_{VW}\left[{}^{(4)}\Gamma^{PQTU}_{RSVW}-4\delta_{RT}\,{}^{(3)}\Gamma^{PQU}_{VWS}+2\delta_{RT}\delta_{SU}\Gamma^{PQ}_{VW}\right],\\
\langle\hat f\hat w\rangle={}&\tfrac14\sum f_{PQ}w^{TU}_{VW}\left[{}^{(3)}\Gamma^{PTU}_{QVW}+2\delta_{QT}\Gamma^{PU}_{VW}\right],
\end{aligned}
$$

and $\langle\hat f^2\rangle$ follows from [`RDM-EQ-107`](#rdm-eq-107) in spin
orbitals. This is [`RDM-EQ-013`](../../formulation/rdm/rdm.md#rdm-eq-013). The
products are formed with the complete operator, so the value refers to the full
active determinant space whatever $\mathcal D$ is.

For [`RDM-EQ-025`](../../formulation/rdm/rdm.md#rdm-eq-025) split $\hat H'\Psi$ with
$\hat P_{\mathcal D}$, where $\hat P_{\mathcal D}\Psi=\Psi$. The part inside is
$(E-E_{\mathrm{core}})\Psi+\hat P_{\mathcal D}(\hat H_{\mathcal A}-E)\Psi$, whose two
terms are orthogonal because $E$ is the mean value. The part outside is orthogonal
to both.

## Special states

For one determinant, $\eta_{\mathbf Q}\ne0$ requires all $Q_j\in\Theta$, and
$\langle\eta_{\mathbf P}|\eta_{\mathbf Q}\rangle$ requires equal remaining sets, hence
$\mathbf P=\pi\mathbf Q$:

<a id="rdm-eq-110"></a>
**Equation `RDM-EQ-110`**

$$
{}^{(k)}\Gamma^{\mathbf P}_{\mathbf Q}=\sum_{\pi}\epsilon_{\pi}\prod_{j=1}^{k}\delta_{P_{j}Q_{\pi(j)}}\,[Q_{\pi(j)}\in\Theta],
$$

the expansion of the determinant in [`RDM-EQ-014`](../../formulation/rdm/rdm.md#rdm-eq-014).
[Löwdin (1955)](../../references/bibliography.md#lowdin-1955), p. 1513, states the
determinant form for a single determinant, not for its projected sum, and
[Coleman (1963)](../../references/bibliography.md#coleman-1963) p. 685 (9.8) the pair case with unit trace.

An inactive spin orbital is occupied in every determinant. Let
$\hat C^{\dagger}$ create all of them, an even number, so that it commutes with
the active operators. For $\Psi_{\mathrm{tot}}=\hat C^{\dagger}\Psi$ each inactive
annihilator needs an inactive creator of equal index:

<a id="rdm-eq-111"></a>
**Equation `RDM-EQ-111`**

$$
\langle a_P^{\dagger}a_Q^{\dagger}a_Sa_R\rangle_{\mathrm{tot}}=
\begin{cases}
\delta_{PR}\delta_{QS}-\delta_{PS}\delta_{QR},&P,Q,R,S\ \text{inactive},\\
\delta_{PR}\gamma^{Q}_{S},&P,R\ \text{inactive};\ Q,S\ \text{active},\\
\Gamma^{PQ}_{RS},&\text{all active},
\end{cases}
$$

the other mixed cases following by antisymmetry and all remaining ones being
zero. This is [`RDM-EQ-015`](../../formulation/rdm/rdm.md#rdm-eq-015).

For [`RDM-EQ-016`](../../formulation/rdm/rdm.md#rdm-eq-016) take orthonormal
eigenvectors $v_i$ of $\bar\gamma$ and $b_{i\sigma}=\sum_pv_{pi}a_{p\sigma}$. Then
$\sum_{\sigma}\langle b_{i\sigma}^{\dagger}b_{j\sigma}\rangle=(v^{\dagger}\bar\gamma v)_{ij}=n_i\delta_{ij}$.
The adjoint $b_{i\sigma}^{\dagger}=\sum_pv_{pi}^{\ast}a_{p\sigma}^{\dagger}$ creates the
orbital $\sum_pv_{pi}^{\ast}\phi_p$. From
$b_{i\sigma}^{\dagger}b_{i\sigma}+b_{i\sigma}b_{i\sigma}^{\dagger}=1$ each spin
contributes between zero and one, and the trace of $\bar\gamma$ is $N$. The name follows Coleman (1963), p. 670, who calls the
eigenfunctions of the one-particle matrix natural orbitals.

## Positivity conditions

Every condition is $\langle\hat O^{\dagger}\hat O\rangle\ge0$ for a family of
operators. For $\hat O=\sum_{P<Q}x_{PQ}a_P^{\dagger}a_Q^{\dagger}$ and
$\hat O=\sum x_{PQ}a_P^{\dagger}a_Q$ the matrices are

<a id="rdm-eq-112"></a>
**Equation `RDM-EQ-112`**

$$
\begin{aligned}
a_Qa_Pa_R^{\dagger}a_S^{\dagger}={}&a_R^{\dagger}a_S^{\dagger}a_Qa_P+\delta_{PR}\left(\delta_{QS}-a_S^{\dagger}a_Q\right)-\delta_{PS}\left(\delta_{QR}-a_R^{\dagger}a_Q\right)-\delta_{QS}a_R^{\dagger}a_P+\delta_{QR}a_S^{\dagger}a_P,\\
a_Q^{\dagger}a_Pa_R^{\dagger}a_S={}&\delta_{PR}a_Q^{\dagger}a_S-a_Q^{\dagger}a_R^{\dagger}a_Pa_S .
\end{aligned}
$$

These give [`RDM-EQ-017`](../../formulation/rdm/rdm.md#rdm-eq-017) and
[`RDM-EQ-018`](../../formulation/rdm/rdm.md#rdm-eq-018).

For three operators $\langle\hat O^{\dagger}\hat O\rangle$ contains the 3-RDM. Let
$\hat X,\hat Y$ be products of three field operators each. Expand both orders
of the product into normal-ordered terms. The uncontracted terms are
$\{\hat X\hat Y\}$ and $\{\hat Y\hat X\}$, and exchanging two odd blocks inside
a normal-ordered product costs $(-1)^{3\cdot3}$:

<a id="rdm-eq-113"></a>
**Equation `RDM-EQ-113`**

$$
\{\hat X\hat Y\}+\{\hat Y\hat X\}=0,\qquad
\deg(\hat X\hat Y+\hat Y\hat X)\le4 .
$$

Braces denote normal ordering and $\deg$ the number of field operators left. The
sum therefore needs only the 1- and 2-RDM, and is still positive:

<a id="rdm-eq-114"></a>
**Equation `RDM-EQ-114`**

$$
\sum_{IJ}x_I^{\ast}x_J\langle\hat O_I^{\dagger}\hat O_J+\hat O_J\hat O_I^{\dagger}\rangle
=\lVert\hat O_x\Psi\rVert^2+\lVert\hat O_x^{\dagger}\Psi\rVert^2\ge0,\qquad \hat O_x=\sum_Jx_J\hat O_J.
$$

For $\hat O_{PQR}=a_Ra_Qa_P$ the second product contributes the constant
$\det[\delta]$, the one-body terms with the sign of one exchange and the
two-body terms. In both products the total coefficient of a two-body
term comes from single contractions, that of a one-body term from double and
that of the constant from triple contractions; only
$\hat O_J\hat O_I^{\dagger}$ has contractions in the vacuum sense. There are
$3!=6$ triple, $18$ double and $9$ single contractions. In
$\mathsf A_{PQR}\mathsf A_{STU}$ with 36 terms each distinct constant occurs 6
times, each distinct one-body term 2 times and each distinct two-body term 4 times,
hence the weights $\tfrac16,\tfrac12,\tfrac14$ of
[`RDM-EQ-019`](../../formulation/rdm/rdm.md#rdm-eq-019).

For $\hat W_{PQR}=a_P^{\dagger}a_Ra_Q$ the two orders give, before
antisymmetrization is made explicit,

<a id="rdm-eq-115"></a>
**Equation `RDM-EQ-115`**

$$
\begin{aligned}
\langle\hat W_{PQR}^{\dagger}\hat W_{STU}\rangle={}&\delta_{PS}\Gamma^{QR}_{TU}-{}^{(3)}\Gamma^{QRS}_{TUP},\\
\langle\hat W_{STU}\hat W_{PQR}^{\dagger}\rangle={}&{}^{(3)}\Gamma^{QRS}_{TUP}+\mathsf A_{QR}\mathsf A_{TU}\left(\tfrac12\delta_{QT}\delta_{RU}\gamma^{S}_{P}-\delta_{QT}\Gamma^{SR}_{PU}\right).
\end{aligned}
$$

The first line uses $a_Pa_S^{\dagger}=\delta_{PS}-a_S^{\dagger}a_P$ between
$a_Q^{\dagger}a_R^{\dagger}$ and $a_Ua_T$; the second moves
$a_Ua_T$ past $a_Q^{\dagger}a_R^{\dagger}$ with
[`RDM-EQ-108`](#rdm-eq-108). The 3-RDM cancels and
[`RDM-EQ-020`](../../formulation/rdm/rdm.md#rdm-eq-020) remains, since
$\Gamma^{QR}_{TU}=\tfrac14\mathsf A_{QR}\mathsf A_{TU}\Gamma^{QR}_{TU}$.

Adding a one-body part to the first product only keeps the cancellation. Both
$\hat W_{PQR}$ and $a_S$ remove one electron, so their images lie in the same
$(N-1)$-electron space and the cross term is in general not zero:

<a id="rdm-eq-116"></a>
**Equation `RDM-EQ-116`**

$$
\left\lVert\Big(\hat W_x+\sum_Sz_Sa_S\Big)\Psi\right\rVert^2+\lVert\hat W_x^{\dagger}\Psi\rVert^2\ge0,\qquad
\langle\hat W_{PQR}^{\dagger}a_S\rangle=\langle a_Q^{\dagger}a_R^{\dagger}a_Pa_S\rangle=\Gamma^{QR}_{SP}.
$$

Its matrix is [`RDM-EQ-021`](../../formulation/rdm/rdm.md#rdm-eq-021). Setting $z=0$
gives $\mathsf T^{(2)}$, and the minimum over a smaller set of unit vectors is
not lower, which is the last relation of
[`RDM-EQ-022`](../../formulation/rdm/rdm.md#rdm-eq-022).

### Comparison with the sources

The conditions were derived above and then compared with the printed
equations, converted to [`NOT-EQ-010`](../../formulation/notation.md#not-eq-010).
The [notes](../../notes/rdm/m8-rdm-notes.md#convention-conversion) hold the
conversion table.

- [Zhao et al. (2004)](../../references/bibliography.md#zhao-2004) (10)–(17):
  their $\Gamma(i,j;i',j')$ is $\Gamma^{i'j'}_{ij}$ here. $\mathsf Q$ and
  $\mathsf T^{(2)}$ agree, $\mathsf T^{(2)}$ up to the order of the
  annihilators in $\hat W$, which changes the sign of every row and column
  alike. $\mathsf T^{(1)}$ agrees with their operator form (14).
- [Garrod and Percus (1964)](../../references/bibliography.md#garrod-percus-1964)
  (5.7), (5.11): their centered operator subtracts the product of one-particle
  matrices; the form used here is the linear one of
  [Nakata et al. (2001)](../../references/bibliography.md#nakata-2001) (2.14),
  (2.16). The two matrices differ. At fixed particle number the two conditions are
  equivalent: Zhao et al. (2004), p. 2097, section II B, after (13).
- [Erdahl (1978)](../../references/bibliography.md#erdahl-1978), pp. 715–717,
  is a precedent, not the source: two restricted classes of real cubic plus linear polynomials, each with one of two
  symmetry types of the cubic part, whose squares have degree at most four, and a diagonal three-index
  example. The individual complex operators above, the explicit matrices and the border are not
  printed there; they rest on this derivation.
- $\mathsf T^{(2\prime)}$ is compared with
  [Nakata et al. (2008)](../../references/bibliography.md#nakata-2008), p. 164113-4, section II B,
  who credit it to other works (their refs. 28 and 29) that were not consulted here.

## Perturbation bound

Annihilators have norm one, so $\lVert\eta_{\mathbf Q}\rVert\le\lVert\Psi\rVert$ and
$\eta_{\mathbf Q}$ is linear in $\Psi$:

<a id="rdm-eq-117"></a>
**Equation `RDM-EQ-117`**

$$
\langle\eta'_{\mathbf P}|\eta'_{\mathbf Q}\rangle-\langle\eta_{\mathbf P}|\eta_{\mathbf Q}\rangle
=\langle\eta'_{\mathbf P}-\eta_{\mathbf P}|\eta'_{\mathbf Q}\rangle+\langle\eta_{\mathbf P}|\eta'_{\mathbf Q}-\eta_{\mathbf Q}\rangle,\qquad
\sin\vartheta\le\frac{\lVert r\rVert}{g}.
$$

The first relation bounds the change by $2\lVert\Psi'-\Psi\rVert$; a global phase
is free. For the second, expand $\Psi'$ in eigenvectors: the part orthogonal to
$\Psi$ has norm $\sin\vartheta$ and is multiplied by at least $g$ in the
residual. After the phase is chosen,
$\lVert\Psi'-\Psi\rVert=2\sin(\vartheta/2)\le\sqrt2\sin\vartheta$ for
$0\le\vartheta\le\pi/2$. A degenerate root has $g=0$ and no bound. This is [`RDM-EQ-023`](../../formulation/rdm/rdm.md#rdm-eq-023).

## Packed positions

Increasing $m$-tuples of nonnegative integers with largest member below $t$
number $\binom tm$. In the order that compares the largest member first, the
tuples before $(t_1,\ldots,t_m)$ are those with a smaller largest member, or with
the same one and an earlier rest:

<a id="rdm-eq-118"></a>
**Equation `RDM-EQ-118`**

$$
\operatorname{pos}(t_1,\ldots,t_m)=\binom{t_m}{m}+\operatorname{pos}(t_1,\ldots,t_{m-1}),\qquad\operatorname{pos}(\,)=0 .
$$

The map is a bijection onto $0,\ldots,\binom{n_{\mathcal A}}{m}-1$, the same order as the
[M7 string rank](../../design/ci.md). Column $j$ of an upper triangle is
preceded by $1+2+\cdots+j=j(j+1)/2$ elements, which gives
[`RDM-EQ-024`](../../formulation/rdm/rdm.md#rdm-eq-024).

<a id="transformations-and-checks"></a>
## Transformations and checks

| ID | Transformation | Exact check |
| --- | --- | --- |
| `RDM-TR-001` | [`RDM-EQ-101`](#rdm-eq-101) → [`RDM-EQ-004`](../../formulation/rdm/rdm.md#rdm-eq-004) | Operator action against the string form, all blocks, arbitrary determinant sets |
| `RDM-TR-002` | [`RDM-EQ-103`](#rdm-eq-103) → [`RDM-EQ-006`](../../formulation/rdm/rdm.md#rdm-eq-006), [`RDM-EQ-007`](../../formulation/rdm/rdm.md#rdm-eq-007) | Exact traces and contractions |
| `RDM-TR-003` | [`RDM-EQ-105`](#rdm-eq-105)–[`RDM-EQ-109`](#rdm-eq-109) → [`RDM-EQ-010`](../../formulation/rdm/rdm.md#rdm-eq-010)–[`RDM-EQ-013`](../../formulation/rdm/rdm.md#rdm-eq-013), [`RDM-EQ-025`](../../formulation/rdm/rdm.md#rdm-eq-025) | Hermitian complex integer Hamiltonians; full, leaking and leak-free truncated spaces |
| `RDM-TR-004` | [`RDM-EQ-112`](#rdm-eq-112)–[`RDM-EQ-116`](#rdm-eq-116) → [`RDM-EQ-017`](../../formulation/rdm/rdm.md#rdm-eq-017)–[`RDM-EQ-022`](../../formulation/rdm/rdm.md#rdm-eq-022) | [Local operator identities](../../verification/rdm.md#mathematical-checks) for all index patterns; full quadratic forms with a nonzero border term; exact inertia |
| `RDM-TR-005` | [`RDM-EQ-110`](#rdm-eq-110), [`RDM-EQ-111`](#rdm-eq-111) → [`RDM-EQ-014`](../../formulation/rdm/rdm.md#rdm-eq-014)–[`RDM-EQ-016`](../../formulation/rdm/rdm.md#rdm-eq-016) | Explicit determinants including the inactive orbitals; projector on the complex natural orbital |
| `RDM-TR-006` | [`RDM-EQ-117`](#rdm-eq-117) → [`RDM-EQ-023`](../../formulation/rdm/rdm.md#rdm-eq-023) | Small Hermitian matrices with known exact spectrum; squared inequalities in exact arithmetic |
| `RDM-TR-007` | [`RDM-EQ-118`](#rdm-eq-118) → [`RDM-EQ-024`](../../formulation/rdm/rdm.md#rdm-eq-024) | Enumeration of all tuples and addresses for small $n$ |

The checks are in [`verify_rdm.py`](../../../tools/symbolic/verify_rdm.py) (part A of the
[design](../../design/rdm.md#implementation-parts)); the
[record](../../verification/rdm.md#record-part-a) states which are universal and
which are finite evidence.
