# Minimum residuals with a positive definite preconditioner

M10, part B. Independent derivation, proposed on 2026-12-26 by an AI agent, reviewed by a second and corrected after a judgement by a third; accepted by the owner on 2026-12-30. For the [formulation](../../formulation/linalg/minimum-residuals.md), whose symbols are used. [Paige and Saunders (1975)](../../references/bibliography.md#paige-saunders-1975) had been read before; what is theirs and what is not is listed in the [notes](../../notes/mp2/m10-mp2-gradients-notes.md#solver-comparison).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`MNR-EQ-101`](#mnr-eq-101) | Congruent system | [`MNR-EQ-001`](../../formulation/linalg/minimum-residuals.md#mnr-eq-001) |
| [`MNR-EQ-102`](#mnr-eq-102) | Lanczos relation without a root of $M$ | [`MNR-EQ-001`](../../formulation/linalg/minimum-residuals.md#mnr-eq-001) |
| [`MNR-EQ-103`](#mnr-eq-103) | Least-squares problem of a step | [`MNR-EQ-003`](../../formulation/linalg/minimum-residuals.md#mnr-eq-003) |
| [`MNR-EQ-104`](#mnr-eq-104) | One column under three rotations | [`MNR-EQ-002`](../../formulation/linalg/minimum-residuals.md#mnr-eq-002) |
| [`MNR-EQ-105`](#mnr-eq-105) | Residual in the Lanczos vectors | [`MNR-EQ-004`](../../formulation/linalg/minimum-residuals.md#mnr-eq-004) |
| [`MNR-EQ-106`](#mnr-eq-106) | Solution of a singular system | [`MNR-EQ-106`](#mnr-eq-106) |
| [`MNR-EQ-107`](#mnr-eq-107) | Residual of a Ritz vector | [`MNR-EQ-005`](../../formulation/linalg/minimum-residuals.md#mnr-eq-005) |

**MNR-AS-001.** $A$ is real symmetric, $M$ real symmetric positive definite and the same in all steps. **MNR-AS-002.** Exact arithmetic.

## Congruence and Lanczos vectors

$M^{-1}A$ is not symmetric, so the recursion for symmetric matrices must not be applied to it. Take instead

<a id="mnr-eq-101"></a>
**Equation `MNR-EQ-101`**

$$
Bw=b,\qquad B=M^{-1/2}AM^{-1/2},\qquad w=M^{1/2}z,\qquad b=M^{-1/2}y .
$$

$B$ is symmetric and has as many negative and as many zero eigenvalues as $A$, and $\lVert b-Bw\rVert_2=\lVert M^{-1/2}(y-Az)\rVert_2$. The Lanczos vectors $v_k$ of $B$, started with $b-Bw_0$, satisfy $\beta_{k+1}v_{k+1}=Bv_k-\alpha_kv_k-\beta_kv_{k-1}$ and are orthonormal. Put $p_k=M^{1/2}v_k$ and $q_k=M^{-1/2}v_k=M^{-1}p_k$. All roots of $M$ cancel:

<a id="mnr-eq-102"></a>
**Equation `MNR-EQ-102`**

$$
q_j^{T}p_k=\delta_{jk},\qquad A[q_1\cdots q_k]=[p_1\cdots p_{k+1}]\,\bar T_k,\qquad \alpha_k=q_k^{T}Aq_k ,
$$

with $\bar T_k$ the matrix $T_k$ and below it the row $(0,\ldots,0,\beta_{k+1})$. A norm $\lVert v\rVert_2$ of the congruent system is $(p^{T}M^{-1}p)^{1/2}$ here. This is [`MNR-EQ-001`](../../formulation/linalg/minimum-residuals.md#mnr-eq-001).

## The least-squares problem

Write $z_k=z_0+\sum_jq_ju_j$. Then $y-Az_k=\beta_1p_1-[p_1\cdots p_{k+1}]\bar T_ku$, and by the orthogonality

<a id="mnr-eq-103"></a>
**Equation `MNR-EQ-103`**

$$
\lVert M^{-1/2}(y-Az_k)\rVert_2=\lVert\beta_1e_1-\bar T_ku\rVert_2 .
$$

The dimension is $k+1$ by $k$, whatever the order of $A$. Bring $\bar T_k$ to upper triangular form with reflections in the planes $(j,j+1)$, $\begin{pmatrix}c_j&s_j\\s_j&-c_j\end{pmatrix}$. Column $k$ has the elements $\beta_k,\alpha_k,\beta_{k+1}$ in the rows $k-1,k,k+1$. The reflections $k-2$, $k-1$ and $k$ act on it:

<a id="mnr-eq-104"></a>
**Equation `MNR-EQ-104`**

$$
\begin{pmatrix}0\\\beta_k\end{pmatrix}\to\begin{pmatrix}s_{k-2}\beta_k\\-c_{k-2}\beta_k\end{pmatrix},\qquad
\begin{pmatrix}-c_{k-2}\beta_k\\\alpha_k\end{pmatrix}\to\begin{pmatrix}\delta_k\\\bar\gamma_k\end{pmatrix},\qquad
\begin{pmatrix}\bar\gamma_k\\\beta_{k+1}\end{pmatrix}\to\begin{pmatrix}\gamma_k\\0\end{pmatrix} .
$$

This gives [`MNR-EQ-002`](../../formulation/linalg/minimum-residuals.md#mnr-eq-002); the start values $c_0=-1$, $s_0=0$ make the formulas valid for the first two columns. The right-hand side $\beta_1e_1$ becomes a vector whose elements are $\phi_{j-1}c_j$ for $j\le k$ and whose last one is $\phi_k=\beta_1s_1\cdots s_k$, the norm that cannot be removed. Let $R$ be the triangular matrix. The vectors $d_j$ defined by
$[d_1\cdots d_k]R=[q_1\cdots q_k]$ depend on the first $j$ columns only, so they need not be recomputed, and $z_k=z_0+\sum_jd_j\phi_{j-1}c_j$: [`MNR-EQ-003`](../../formulation/linalg/minimum-residuals.md#mnr-eq-003).

## Residual

In the congruent system the residual is orthogonal to the images of all directions used, which reads $(Aq_j)^{T}M^{-1}r_k=0$ for $j\le k$ here; without $M^{-1}$ between them the vectors are not orthogonal in general. In the rotated basis only the last component $\phi_k$ is left. Let $h_{k+1}$ be the vector belonging to this component, $r_k=\phi_kh_{k+1}$. The reflection $k$ mixes $h_k$ and $p_{k+1}$:

<a id="mnr-eq-105"></a>
**Equation `MNR-EQ-105`**

$$
h_{k+1}=s_kh_k-c_kp_{k+1},\qquad h_1=p_1,\qquad r_k=\phi_kh_{k+1}=s_k^2r_{k-1}-\phi_kc_kp_{k+1} .
$$

The last step uses $\phi_k=\phi_{k-1}s_k$. If $\beta_{k+1}=0$ there is no $p_{k+1}$; its term, which has the factor $\phi_k=0$, is left out.

## End

$\gamma_k^2=\bar\gamma_k^2+\beta_{k+1}^2$ vanishes only with $\beta_{k+1}$. If $\beta_{k+1}=0$, the last column of the basis and the last row of $\bar T_k$ are left out, and $A[q_1\cdots q_k]=[p_1\cdots p_k]T_k$. If $\bar\gamma_k\ne0$, $T_k$ is regular, $s_k=0$ and $r_k=0$. If $\bar\gamma_k=0$, $T_k$ is singular. Its first $k-1$ columns are independent, because $\beta_2,\ldots,\beta_k\ne0$, so that the images $Aq_1,\ldots,Aq_k$ span the same space as the first $k-1$ of them, and $z_{k-1}$ is already a minimum over the first $k$ vectors. The space of the
$p_j$ is invariant under $AM^{-1}$, so $AM^{-1}r_{k-1}$ lies in it; by the orthogonality above it is orthogonal, with $M^{-1}$ between the vectors, to every $p_j$. Hence $AM^{-1}r_{k-1}=0$, which is the condition of a minimum over all $z$. This case occurs only if $r_{k-1}\ne0$, that is, if the system has no solution: for a solvable system $b$ and all $v_j$ lie in the range of $B$, on which $B$ is regular.

For a singular $A$, solvable system and $z_0=0$, all $w_k=M^{1/2}z_k$ lie in that range:

<a id="mnr-eq-106"></a>
**Equation `MNR-EQ-106`**

$$
Al=0\ \Longrightarrow\ l^{T}Mz_k=(M^{1/2}l)^{T}w_k=0 .
$$

Every solution is $z+l$ with $(z+l)^{T}M(z+l)=z^{T}Mz+l^{T}Ml$, so $z$ has the least $M$-norm.

## Ritz values

Let $T_ku=\theta u$, $u^{T}u=1$ and $v=\sum_jq_ju_j$. From [`MNR-EQ-102`](#mnr-eq-102)

<a id="mnr-eq-107"></a>
**Equation `MNR-EQ-107`**

$$
Av-\theta Mv=\beta_{k+1}u_k\,p_{k+1},\qquad v^{T}Mv=1,\qquad v^{T}Av=\theta .
$$

In the congruent system this is a residual of norm $\beta_{k+1}|u_k|$ for the unit vector $M^{1/2}v$. Expanding the vector in eigenvectors of $B$, at least one eigenvalue lies within this distance of $\theta$: [`MNR-EQ-005`](../../formulation/linalg/minimum-residuals.md#mnr-eq-005).

**Error of the matrix.** If the products belong to $A+E$ with a symmetric $E$ and the same $M$, each ordered eigenvalue of $B$ moves by at most $\lVert M^{-1/2}EM^{-1/2}\rVert_2\le\lVert E\rVert_2/\lambda_{\min}(M)$. Nothing is said here about the size of $E$.

<a id="mnr-checks"></a>
## Transformations and checks

[`verify_minimum_residuals.py`](../../../tools/symbolic/verify_minimum_residuals.py) (CTest `symbolic-minimum-residuals`). Exact although norms occur: with rational $A$, $M$, $y$ every number of the recursion is a rational times one square root, and in each sum all terms have the same root. The program refuses anything else. The reference is the least-squares problem over the Krylov vectors, solved by elimination. Finite evidence for nine systems of order two to four.

| ID | Transformation | Check |
| --- | --- | --- |
| `MNR-TR-001` | [`MNR-EQ-101`](#mnr-eq-101), [`MNR-EQ-102`](#mnr-eq-102) → [`MNR-EQ-001`](../../formulation/linalg/minimum-residuals.md#mnr-eq-001) | $q_j^{T}p_k$, $q=M^{-1}p$, tridiagonal form with the recorded coefficients and their signs, no negative $\beta_k$ or $\phi_k$ |
| `MNR-TR-002` | [`MNR-EQ-103`](#mnr-eq-103), [`MNR-EQ-104`](#mnr-eq-104) → [`MNR-EQ-002`](../../formulation/linalg/minimum-residuals.md#mnr-eq-002), [`MNR-EQ-003`](../../formulation/linalg/minimum-residuals.md#mnr-eq-003) | Every $z_k$ and $\phi_k$; positive, indefinite, $M$ not diagonal, start not zero. Controls: no $\varepsilon_k$; wrong $c_0$ |
| `MNR-TR-003` | [`MNR-EQ-105`](#mnr-eq-105) → [`MNR-EQ-004`](../../formulation/linalg/minimum-residuals.md#mnr-eq-004) | Every $r_k$; $(Aq_j)^{T}M^{-1}r_k=0$. Control: without $M^{-1}$ |
| `MNR-TR-004` | End of the space | Zero diagonal and a singular $T_k$ on the way; singular and solvable; not solvable with $AM^{-1}r=0$ |
| `MNR-TR-005` | [`MNR-EQ-106`](#mnr-eq-106) | $l^{T}Mz=0$. Control: two $M$, two solutions |
| `MNR-TR-006` | [`MNR-EQ-107`](#mnr-eq-107) → [`MNR-EQ-005`](../../formulation/linalg/minimum-residuals.md#mnr-eq-005) | Number of negative Ritz values against that of $A$; an eigenvalue within $\beta_2$ of $\alpha_1$. The bound for larger $k$ is not checked by the program |
