# Reduced density matrices of CI wave functions

M8 normative specification, reviewed and judged on 2026-12-23, awaiting owner approval. See
[notation](../notation.md#rdm-notation), the
[derivation](../../derivations/rdm/rdm.md), the [design](../../design/rdm.md),
the [verification plan](../../verification/rdm.md) and the
[working notes](../../notes/rdm/m8-rdm-notes.md). The definitions are
[`NOT-EQ-009`](../notation.md#not-eq-009)–[`NOT-EQ-012`](../notation.md#not-eq-012)
and are not changed here: no factor $1/k!$, creation indices upper.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`RDM-EQ-001`](#rdm-eq-001) | Annihilation vectors and Gram form | [`RDM-EQ-001`](#rdm-eq-001) |
| [`RDM-EQ-002`](#rdm-eq-002) | Spin selection | [`RDM-EQ-002`](#rdm-eq-002) |
| [`RDM-EQ-003`](#rdm-eq-003) | Antisymmetry and Hermiticity | [`RDM-EQ-003`](#rdm-eq-003) |
| [`RDM-EQ-004`](#rdm-eq-004) | String form and phase | [`RDM-EQ-004`](#rdm-eq-004) |
| [`RDM-EQ-005`](#rdm-eq-005) | Abelian label selection | [`RDM-EQ-005`](#rdm-eq-005) |
| [`RDM-EQ-006`](#rdm-eq-006) | Traces | [`RDM-EQ-006`](#rdm-eq-006) |
| [`RDM-EQ-007`](#rdm-eq-007) | Contractions | [`RDM-EQ-007`](#rdm-eq-007) |
| [`RDM-EQ-008`](#rdm-eq-008) | Spin-summed matrices | [`RDM-EQ-008`](#rdm-eq-008) |
| [`RDM-EQ-009`](#rdm-eq-009) | Spin exchange at zero projection | [`RDM-EQ-009`](#rdm-eq-009) |
| [`RDM-EQ-010`](#rdm-eq-010) | Energy from the 1- and 2-RDM | [`RDM-EQ-010`](#rdm-eq-010) |
| [`RDM-EQ-011`](#rdm-eq-011) | Total spin from the 2-RDM | [`RDM-EQ-011`](#rdm-eq-011) |
| [`RDM-EQ-012`](#rdm-eq-012) | Square of a one-body operator | [`RDM-EQ-012`](#rdm-eq-012) |
| [`RDM-EQ-013`](#rdm-eq-013) | Expectation value of the squared Hamiltonian | [`RDM-EQ-013`](#rdm-eq-013) |
| [`RDM-EQ-014`](#rdm-eq-014) | One determinant | [`RDM-EQ-014`](#rdm-eq-014) |
| [`RDM-EQ-015`](#rdm-eq-015) | Inactive orbitals | [`RDM-EQ-015`](#rdm-eq-015) |
| [`RDM-EQ-016`](#rdm-eq-016) | Natural occupations | [`RDM-EQ-016`](#rdm-eq-016) |
| [`RDM-EQ-017`](#rdm-eq-017) | Two-hole matrix Q | [`RDM-EQ-017`](#rdm-eq-017) |
| [`RDM-EQ-018`](#rdm-eq-018) | Particle-hole matrix G | [`RDM-EQ-018`](#rdm-eq-018) |
| [`RDM-EQ-019`](#rdm-eq-019) | Three-index matrix T1 | [`RDM-EQ-019`](#rdm-eq-019) |
| [`RDM-EQ-020`](#rdm-eq-020) | Three-index matrix T2 | [`RDM-EQ-020`](#rdm-eq-020) |
| [`RDM-EQ-021`](#rdm-eq-021) | Bordered matrix T2' | [`RDM-EQ-021`](#rdm-eq-021) |
| [`RDM-EQ-022`](#rdm-eq-022) | Necessary conditions | [`RDM-EQ-022`](#rdm-eq-022) |
| [`RDM-EQ-023`](#rdm-eq-023) | Sensitivity to the vector error | [`RDM-EQ-023`](#rdm-eq-023) |
| [`RDM-EQ-024`](#rdm-eq-024) | Packed index | [`RDM-EQ-024`](#rdm-eq-024) |
| [`RDM-EQ-025`](#rdm-eq-025) | Leakage out of the determinant space | [`RDM-EQ-025`](#rdm-eq-025) |

## Scope

One- to four-particle reduced density matrices of every CI root returned by
the [M7 models](../ci/ci.md#ci-eq-004), one-particle transition matrices
between two roots, spin-summed matrices of orders one and two, and the
relations used as checks: traces, contractions, symmetry, the recomputed
energy, the total spin, $\langle\hat H^2\rangle$, and necessary
N-representability conditions. The variational determination of a 2-RDM is
outside the roadmap. All orbitals below are active orbitals
$1,\ldots,n_{\mathcal A}$ of [`CI-EQ-001`](../ci/ci.md#ci-eq-001);
[`RDM-EQ-015`](#rdm-eq-015) restores the inactive ones. In this document
$N$ and $N_{\sigma}$ stand for $N_{\mathcal A}$ and $N^{\mathcal A}_{\sigma}$.
Expressions hold for complex coefficients and orbitals unless stated;
$\Psi$ is normalized.

## Construction

Spin orbitals are ordered as in [`DET-EQ-001`](../ci/ci.md#det-eq-001): all
alpha before all beta, then by orbital number. For a tuple
$\mathbf Q=(Q_1,\ldots,Q_k)$ define the annihilation vector
$|\eta_{\mathbf Q}\rangle$. For two states $\Psi^{0}$ and $\Psi^{1}$ with equal
electron counts ([`RDM-EQ-101`](../../derivations/rdm/rdm.md#rdm-eq-101)),

<a id="rdm-eq-001"></a>
**Equation `RDM-EQ-001`**

$$
|\eta_{\mathbf Q}\rangle=a_{Q_k}\cdots a_{Q_1}|\Psi\rangle,\qquad
{}^{(k)}\Gamma^{\mathbf P}_{\mathbf Q}[\Psi^{0},\Psi^{1}]
=\langle\Psi^{0}|a_{P_1}^{\dagger}\cdots a_{P_k}^{\dagger}a_{Q_k}\cdots a_{Q_1}|\Psi^{1}\rangle
=\langle\eta^{0}_{\mathbf P}|\eta^{1}_{\mathbf Q}\rangle .
$$

The density matrix [`NOT-EQ-011`](../notation.md#not-eq-011) is the case
$\Psi^{0}=\Psi^{1}=\Psi$; otherwise the matrix is a transition density matrix
and the first state is the bra. $\Psi^{0}$ and $\Psi^{1}$ may belong to
different CI spaces, for example to different Abelian labels.

Let $k_{\sigma}(\mathbf P)$ count the indices of spin $\sigma$ in $\mathbf P$.
Both states have the same $N_{\alpha}$ and $N_{\beta}$, hence

<a id="rdm-eq-002"></a>
**Equation `RDM-EQ-002`**

$$
{}^{(k)}\Gamma^{\mathbf P}_{\mathbf Q}=0\quad\text{unless}\quad
k_{\alpha}(\mathbf P)=k_{\alpha}(\mathbf Q)\ \text{and}\ k_{\beta}(\mathbf P)=k_{\beta}(\mathbf Q),\qquad
{}^{(k)}\Gamma^{\mathbf P}_{\mathbf Q}=0\quad\text{if}\ k_{\sigma}>N_{\sigma}.
$$

A **spin block** is labelled by $k_{\alpha}=0,\ldots,k$ with
$k_{\beta}=k-k_{\alpha}$. Its **canonical tuples** are
$(A,B)$ with alpha orbitals $A=(p_1<\cdots<p_{k_{\alpha}})$ followed by beta
orbitals $B=(q_1<\cdots<q_{k_{\beta}})$; there are
$\binom{n_{\mathcal A}}{k_{\alpha}}\binom{n_{\mathcal A}}{k_{\beta}}$. For
permutations $\pi,\rho$ of the $k$ positions with signs
$\epsilon_{\pi},\epsilon_{\rho}$,

<a id="rdm-eq-003"></a>
**Equation `RDM-EQ-003`**

$$
{}^{(k)}\Gamma^{\pi\mathbf P}_{\rho\mathbf Q}=\epsilon_{\pi}\epsilon_{\rho}\,{}^{(k)}\Gamma^{\mathbf P}_{\mathbf Q},\qquad
{}^{(k)}\Gamma^{\mathbf P}_{\mathbf Q}=0\ \text{for a repeated upper or lower index},\qquad
{}^{(k)}\Gamma^{\mathbf P}_{\mathbf Q}[\Psi^{0},\Psi^{1}]={}^{(k)}\Gamma^{\mathbf Q}_{\mathbf P}[\Psi^{1},\Psi^{0}]^{\ast}.
$$

The canonical elements therefore determine the whole tensor, and for one
state a triangle of each block does.

Let $K_{\sigma}$ be strings with $N_{\sigma}-k_{\sigma}$ electrons and
$c_{I_{\alpha}I_{\beta}}$ the CI coefficients, taken as zero for a pair
outside the CI space $\mathcal D$. With
$\nu(K,A)=\sum_{p\in A}|\{r\in K: r<p\}|$
([`RDM-EQ-102`](../../derivations/rdm/rdm.md#rdm-eq-102)),

<a id="rdm-eq-004"></a>
**Equation `RDM-EQ-004`**

$$
X_{K_{\alpha}K_{\beta},AB}=
\begin{cases}
(-1)^{\nu(K_{\alpha},A)+\nu(K_{\beta},B)}\,c_{K_{\alpha}\cup A,\,K_{\beta}\cup B}, & K_{\alpha}\cap A=\varnothing,\ K_{\beta}\cap B=\varnothing,\\
0, & \text{otherwise},
\end{cases}
\qquad
{}^{(k)}\Gamma^{AB}_{A'B'}=\sum_{K_{\alpha}K_{\beta}}(X^{0}_{K_{\alpha}K_{\beta},AB})^{\ast}X^{1}_{K_{\alpha}K_{\beta},A'B'} .
$$

The intermediate strings range over **all** pairs of $N_{\sigma}-k_{\sigma}$
electron strings. The formula is exact for every determinant set
$\mathcal D$, including CIS and CISD; no $K_{\alpha}K_{\beta}$ is required to
satisfy an excitation-level rule of its own.

With the labels of [`DET-EQ-005`](../ci/ci.md#det-eq-005) and
$\Gamma(\mathbf P)=\bigotimes_j\Gamma_{P_j}$, for states of labels
$\Gamma^{0}$ and $\Gamma^{1}$,

<a id="rdm-eq-005"></a>
**Equation `RDM-EQ-005`**

$$
{}^{(k)}\Gamma^{\mathbf P}_{\mathbf Q}[\Psi^{0},\Psi^{1}]=0\quad\text{unless}\quad
\Gamma(\mathbf P)\otimes\Gamma(\mathbf Q)=\Gamma^{0}\otimes\Gamma^{1}.
$$

## Traces and contractions

Over canonical tuples of a spin block, and over all ordered tuples,

<a id="rdm-eq-006"></a>
**Equation `RDM-EQ-006`**

$$
\sum_{(A,B)}{}^{(k)}\Gamma^{AB}_{AB}=\binom{N_{\alpha}}{k_{\alpha}}\binom{N_{\beta}}{k_{\beta}},\qquad
\sum_{P_1\cdots P_k}{}^{(k)}\Gamma^{P_1\cdots P_k}_{P_1\cdots P_k}=\frac{N!}{(N-k)!},
$$

with value zero when $k_{\sigma}>N_{\sigma}$ or $k>N$. For $(k-1)$-tuples
$\mathbf P,\mathbf Q$ in the same spin block and one spin $\sigma$
([`RDM-EQ-103`](../../derivations/rdm/rdm.md#rdm-eq-103)),

<a id="rdm-eq-007"></a>
**Equation `RDM-EQ-007`**

$$
\sum_{r=1}^{n_{\mathcal A}}{}^{(k)}\Gamma^{\mathbf P,r\sigma}_{\mathbf Q,r\sigma}
=\left(N_{\sigma}-k_{\sigma}(\mathbf P)\right)\,{}^{(k-1)}\Gamma^{\mathbf P}_{\mathbf Q},\qquad
\sum_{R}{}^{(k)}\Gamma^{\mathbf P,R}_{\mathbf Q,R}=(N-k+1)\,{}^{(k-1)}\Gamma^{\mathbf P}_{\mathbf Q},
$$

where ${}^{(0)}\Gamma=\langle\Psi^{0}|\Psi^{1}\rangle$. The left sides are
partial traces. A factor can be zero, for example for $N=1$ and $k=2$; the partial
trace is then zero and does not determine the lower matrix. Both relations hold for
transition matrices; a one-particle transition matrix between orthogonal
states has trace zero.

## Spin-summed matrices

For spatial indices, with bars marking spin-summed quantities,

<a id="rdm-eq-008"></a>
**Equation `RDM-EQ-008`**

$$
{}^{(k)}\bar\Gamma^{p_1\cdots p_k}_{q_1\cdots q_k}=\sum_{\sigma_1\cdots\sigma_k}{}^{(k)}\Gamma^{p_1\sigma_1,\ldots,p_k\sigma_k}_{q_1\sigma_1,\ldots,q_k\sigma_k},\qquad
\bar\gamma^{p}_{q}=\gamma^{p\alpha}_{q\alpha}+\gamma^{p\beta}_{q\beta}.
$$

It is symmetric under a **simultaneous** permutation of the upper and lower
positions; it is not antisymmetric in the upper or lower indices alone. The
second relation of [`RDM-EQ-007`](#rdm-eq-007) holds with bars. For a state
of definite total spin the spin-summed matrices are the same for every
projection of the multiplet, while the spin blocks are not. For
$\mathcal M_S=0$ and definite spin, with $\tilde{\mathbf P}$ the tuple with every
spin exchanged ([`RDM-EQ-104`](../../derivations/rdm/rdm.md#rdm-eq-104)),

<a id="rdm-eq-009"></a>
**Equation `RDM-EQ-009`**

$$
{}^{(k)}\Gamma^{\tilde{\mathbf P}}_{\tilde{\mathbf Q}}={}^{(k)}\Gamma^{\mathbf P}_{\mathbf Q}.
$$

A spin-summed transition matrix between states of different total spin is
zero.

## Expectation values

With the active Hamiltonian [`CI-EQ-003`](../ci/ci.md#ci-eq-003), for every CI
space ([`RDM-EQ-105`](../../derivations/rdm/rdm.md#rdm-eq-105)),

<a id="rdm-eq-010"></a>
**Equation `RDM-EQ-010`**

$$
\langle\Psi|\hat H_{\mathcal A}|\Psi\rangle=E_{\mathrm{core}}+\sum_{pq}F^{\mathcal I}_{pq}\bar\gamma^{p}_{q}+\frac12\sum_{pqrs}(pq|rs)\,\bar\Gamma^{pr}_{qs}.
$$

The total spin follows from the 2-RDM in two ways; the second uses only
spin-summed matrices ([`RDM-EQ-106`](../../derivations/rdm/rdm.md#rdm-eq-106)):

<a id="rdm-eq-011"></a>
**Equation `RDM-EQ-011`**

$$
\langle\hat{\mathcal S}^2\rangle=\mathcal M_S^2+\frac N2-\sum_{pq}\Gamma^{p\alpha,q\beta}_{q\alpha,p\beta}
=N-\frac{N^2}4-\frac12\sum_{pq}\bar\Gamma^{pq}_{qp}.
$$

For a spin-free one-body operator $\hat A=\sum_{pq}A_{pq}\hat E_{pq}$
([`RDM-EQ-107`](../../derivations/rdm/rdm.md#rdm-eq-107)),

<a id="rdm-eq-012"></a>
**Equation `RDM-EQ-012`**

$$
\langle\hat A^{\dagger}\hat A\rangle=\sum_{pqs}A_{pq}^{\ast}A_{ps}\bar\gamma^{q}_{s}+\sum_{pqrs}A_{pq}^{\ast}A_{rs}\bar\Gamma^{qr}_{ps}.
$$

With the generators of [`CI-EQ-008`](../ci/ci.md#ci-eq-008) this gives the
angular-momentum values of [`CI-EQ-011`](../ci/ci.md#ci-eq-011).

Let $f_{PQ}=\delta_{\sigma_P\sigma_Q}F^{\mathcal I}_{pq}$ and
$w^{PQ}_{RS}=\delta_{\sigma_P\sigma_R}\delta_{\sigma_Q\sigma_S}(pr|qs)-\delta_{\sigma_P\sigma_S}\delta_{\sigma_Q\sigma_R}(ps|qr)$,
and $\hat H'=\hat H_{\mathcal A}-E_{\mathrm{core}}$. Then
([`RDM-EQ-109`](../../derivations/rdm/rdm.md#rdm-eq-109))

<a id="rdm-eq-013"></a>
**Equation `RDM-EQ-013`**

$$
\begin{aligned}
\langle\hat H'^2\rangle={}&\sum_{PQU}f_{PQ}f_{QU}\gamma^{P}_{U}+\sum_{PQTV}f_{PQ}f_{TV}\Gamma^{PT}_{QV}\\
&+2\,\mathrm{Re}\Big[\frac14\sum f_{PQ}w^{TU}_{VW}\,{}^{(3)}\Gamma^{PTU}_{QVW}+\frac12\sum f_{PT}w^{TU}_{VW}\Gamma^{PU}_{VW}\Big]\\
&+\frac1{16}\sum w^{PQ}_{RS}w^{TU}_{VW}\,{}^{(4)}\Gamma^{PQTU}_{RSVW}-\frac14\sum w^{PQ}_{RS}w^{RU}_{VW}\,{}^{(3)}\Gamma^{PQU}_{VWS}+\frac18\sum w^{PQ}_{RS}w^{RS}_{VW}\Gamma^{PQ}_{VW},
\end{aligned}
$$

sums over all repeated indices. This is $\lVert\hat H'\Psi\rVert^2$ in the
**full** determinant space of the active orbitals. With $E=\langle\hat H_{\mathcal A}\rangle$
and the projector $\hat P_{\mathcal D}$ on the CI space,

<a id="rdm-eq-025"></a>
**Equation `RDM-EQ-025`**

$$
\lVert\hat H'\Psi\rVert^2=(E-E_{\mathrm{core}})^2+\lVert\hat P_{\mathcal D}(\hat H_{\mathcal A}-E)\Psi\rVert^2+\lVert(1-\hat P_{\mathcal D})\hat H'\Psi\rVert^2 .
$$

The last term, the leakage, is zero in a full space (CASCI and full CI). In a
truncated space it is nonnegative and can be zero, for example for two electrons
on an RHF reference, where the CISD space is complete.

For one determinant with occupied set $\Theta$
([`RDM-EQ-110`](../../derivations/rdm/rdm.md#rdm-eq-110)),

<a id="rdm-eq-014"></a>
**Equation `RDM-EQ-014`**

$$
{}^{(k)}\Gamma^{\mathbf P}_{\mathbf Q}=\det\left[\gamma^{P_i}_{Q_j}\right]_{i,j=1}^{k},\qquad
\gamma^{P}_{Q}=\delta_{PQ}\ (P\in\Theta),\ 0\ (P\notin\Theta).
$$

With inactive orbitals, let $\gamma_{\mathcal I}$ be the unit matrix on the inactive
spin orbitals and zero elsewhere, and extend the active matrices by zero. The
matrices of the $(N_{\mathcal A}+2|\mathcal I|)$-electron state are
([`RDM-EQ-111`](../../derivations/rdm/rdm.md#rdm-eq-111))

<a id="rdm-eq-015"></a>
**Equation `RDM-EQ-015`**

$$
\begin{aligned}
(\gamma_{\mathrm{tot}})^{P}_{Q}={}&(\gamma_{\mathcal I})^{P}_{Q}+\gamma^{P}_{Q},\\
(\Gamma_{\mathrm{tot}})^{PQ}_{RS}={}&(\gamma_{\mathcal I})^{P}_{R}(\gamma_{\mathcal I})^{Q}_{S}-(\gamma_{\mathcal I})^{P}_{S}(\gamma_{\mathcal I})^{Q}_{R}+\Gamma^{PQ}_{RS}\\
&+(\gamma_{\mathcal I})^{P}_{R}\gamma^{Q}_{S}+(\gamma_{\mathcal I})^{Q}_{S}\gamma^{P}_{R}-(\gamma_{\mathcal I})^{P}_{S}\gamma^{Q}_{R}-(\gamma_{\mathcal I})^{Q}_{R}\gamma^{P}_{S}.
\end{aligned}
$$

Natural occupations are the eigenvalues of $\bar\gamma$:

<a id="rdm-eq-016"></a>
**Equation `RDM-EQ-016`**

$$
\sum_{q}\bar\gamma^{p}_{q}\,v_{qi}=n_i v_{pi},\qquad 0\le n_i\le2,\qquad\sum_i n_i=N.
$$

The rows of $\bar\gamma$ are creation indices, so the natural orbital is
$\phi_i^{\mathrm{NO}}=\sum_pv_{pi}^{\ast}\phi_p$: its coefficients are the **conjugate** of
the eigenvector. For real matrices the two agree.

## N-representability conditions

$N$-representability asks whether a trial matrix comes from an $N$-electron
state or ensemble. The conditions below are **necessary**, not sufficient.
For the matrices of an actual state they hold as theorems, so here they test
the program and are not constraints. Rows are upper and columns lower tuples.
Write $\mathsf A_{QR}f(Q,R)=f(Q,R)-f(R,Q)$ and $\mathsf A_{PQR}$ for the signed sum
over the six permutations. $\mathsf P$ is ${}^{(2)}\Gamma$ itself over pairs
$P<Q$. The others are

<a id="rdm-eq-017"></a>
**Equation `RDM-EQ-017`**

$$
\begin{aligned}
\mathsf Q_{PQ,RS}={}&\langle\Psi|a_Qa_Pa_R^{\dagger}a_S^{\dagger}|\Psi\rangle\\
={}&\delta_{PR}\delta_{QS}-\delta_{PS}\delta_{QR}-\delta_{PR}\gamma^{S}_{Q}-\delta_{QS}\gamma^{R}_{P}+\delta_{PS}\gamma^{R}_{Q}+\delta_{QR}\gamma^{S}_{P}+\Gamma^{RS}_{PQ},
\end{aligned}
$$

<a id="rdm-eq-018"></a>
**Equation `RDM-EQ-018`**

$$
\mathsf G_{PQ,RS}=\langle\Psi|a_Q^{\dagger}a_Pa_R^{\dagger}a_S|\Psi\rangle=\delta_{PR}\gamma^{Q}_{S}-\Gamma^{QR}_{SP},
$$

over pairs $P<Q$ for $\mathsf Q$ and all ordered pairs for $\mathsf G$. With
$\hat O_{PQR}=a_Ra_Qa_P$ over triples $P<Q<R$
([`RDM-EQ-114`](../../derivations/rdm/rdm.md#rdm-eq-114)),

<a id="rdm-eq-019"></a>
**Equation `RDM-EQ-019`**

$$
\begin{aligned}
\mathsf T^{(1)}_{PQR,STU}={}&\langle\Psi|\hat O_{PQR}^{\dagger}\hat O_{STU}+\hat O_{STU}\hat O_{PQR}^{\dagger}|\Psi\rangle\\
={}&\mathsf A_{PQR}\mathsf A_{STU}\,\delta_{PS}\left(\tfrac16\delta_{QT}\delta_{RU}-\tfrac12\delta_{QT}\gamma^{R}_{U}+\tfrac14\Gamma^{QR}_{TU}\right).
\end{aligned}
$$

With $\hat W_{PQR}=a_P^{\dagger}a_Ra_Q$ over all $P$ and $Q<R$
([`RDM-EQ-115`](../../derivations/rdm/rdm.md#rdm-eq-115)),

<a id="rdm-eq-020"></a>
**Equation `RDM-EQ-020`**

$$
\begin{aligned}
\mathsf T^{(2)}_{PQR,STU}={}&\langle\Psi|\hat W_{PQR}^{\dagger}\hat W_{STU}+\hat W_{STU}\hat W_{PQR}^{\dagger}|\Psi\rangle\\
={}&\mathsf A_{QR}\mathsf A_{TU}\left(\tfrac12\delta_{QT}\delta_{RU}\gamma^{S}_{P}+\tfrac14\delta_{PS}\Gamma^{QR}_{TU}-\delta_{QT}\Gamma^{SR}_{PU}\right).
\end{aligned}
$$

Bordering $\hat W$ by the annihilators $a_S$ in the first product only
([`RDM-EQ-116`](../../derivations/rdm/rdm.md#rdm-eq-116)),

<a id="rdm-eq-021"></a>
**Equation `RDM-EQ-021`**

$$
\mathsf T^{(2\prime)}=
\begin{pmatrix}\mathsf T^{(2)}&Y\\Y^{\dagger}&\gamma\end{pmatrix},\qquad
Y_{PQR,S}=\langle\Psi|\hat W_{PQR}^{\dagger}a_S|\Psi\rangle=\Gamma^{QR}_{SP}.
$$

For the matrices of a normalized state,

<a id="rdm-eq-022"></a>
**Equation `RDM-EQ-022`**

$$
0\preceq\gamma\preceq1,\qquad \mathsf P,\ \mathsf Q,\ \mathsf G,\ \mathsf T^{(1)},\ \mathsf T^{(2)},\ \mathsf T^{(2\prime)}\succeq0,\qquad
\lambda_{\min}(\mathsf T^{(2)})\ge\lambda_{\min}(\mathsf T^{(2\prime)}).
$$

$\mathsf T^{(2)}$ is a principal submatrix of $\mathsf T^{(2\prime)}$, so
positivity of the latter implies that of the former. Every matrix is block
diagonal in the net removed alpha and beta counts of its row operator and,
under [CI-AS-002](../../derivations/ci/ci.md#assumptions), in the product of
the labels in its row.

## Sensitivity

For normalized $\Psi$ and $\Psi'$, and an isolated root with eigenvector $\Psi$ of the
block Hamiltonian, computed unit vector $\Psi'$ of residual norm
$\lVert r\rVert$ and distance $g>0$ from its Ritz value to every other
eigenvalue of the block, counted with multiplicity and for all spins ([`RDM-EQ-117`](../../derivations/rdm/rdm.md#rdm-eq-117)),

<a id="rdm-eq-023"></a>
**Equation `RDM-EQ-023`**

$$
\left|{}^{(k)}\Gamma^{\mathbf P}_{\mathbf Q}[\Psi']-{}^{(k)}\Gamma^{\mathbf P}_{\mathbf Q}[\Psi]\right|\le2\min_{\varphi}\lVert e^{\mathrm i\varphi}\Psi'-\Psi\rVert\le2\sqrt2\,\frac{\lVert r\rVert}{g}.
$$

Density matrices are thus first order in the vector error, unlike the energy.
Inside a degenerate eigenspace they are not functions of the state energy at
all; only averages over the whole eigenspace are.

## Packed index

Number the active orbitals from zero for storage only. The position of an
increasing tuple $t_1<\cdots<t_m$, of a canonical tuple, and of an element with row
$i\le j$ in the upper triangle of block $k_{\alpha}$ are
([`RDM-EQ-118`](../../derivations/rdm/rdm.md#rdm-eq-118))

<a id="rdm-eq-024"></a>
**Equation `RDM-EQ-024`**

$$
\begin{aligned}
\operatorname{pos}(t)={}&\sum_{l=1}^{m}\binom{t_l}{l},\qquad
i(A,B)=\operatorname{pos}(A)+\binom{n_{\mathcal A}}{k_{\alpha}}\operatorname{pos}(B),\\
\ell(k_{\alpha},i,j)={}&\sum_{m=0}^{k_{\alpha}-1}\frac{T_m(T_m+1)}2+i+\frac{j(j+1)}2,\qquad
T_m=\binom{n_{\mathcal A}}{m}\binom{n_{\mathcal A}}{k-m}.
\end{aligned}
$$

Here $\binom nj=0$ for $j>n$ and the empty tuple has position zero. The row is the
upper (creation) tuple. The triangle represents the Hermitian matrix of one
state: an element with $i>j$ is the complex conjugate of the stored one.
Transition matrices are not Hermitian and need full blocks.
