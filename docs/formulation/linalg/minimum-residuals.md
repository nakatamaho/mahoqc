# Minimum residuals for a symmetric linear system

M10, part B. Proposed on 2026-12-26 by an AI agent, reviewed by a second and corrected after a judgement by a third; [implemented](../../design/linear-algebra.md#symmetric-solver) on 2026-12-27, accepted by the owner on 2026-12-30. General numerical mathematics without quantum chemistry. The method is that of [Paige and Saunders (1975)](../../references/bibliography.md#paige-saunders-1975); the preconditioner is added in an own
[derivation](../../derivations/linalg/minimum-residuals.md). Cutoffs, ends and their order are in the [design](../../design/linear-algebra.md#symmetric-solver).

In this document $k$ counts steps and $\alpha_k,\beta_k,\gamma_k,\delta_k,\varepsilon_k$ are scalars of the recursion, not spins, densities or symbols of other documents. All numbers are real.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`MNR-EQ-001`](#mnr-eq-001) | Lanczos recursion with a preconditioner | [`MNR-EQ-001`](#mnr-eq-001) |
| [`MNR-EQ-002`](#mnr-eq-002) | Rotations | [`MNR-EQ-002`](#mnr-eq-002) |
| [`MNR-EQ-003`](#mnr-eq-003) | Approximate solution | [`MNR-EQ-003`](#mnr-eq-003) |
| [`MNR-EQ-004`](#mnr-eq-004) | Residual vector | [`MNR-EQ-004`](#mnr-eq-004) |
| [`MNR-EQ-005`](#mnr-eq-005) | What a Ritz value shows | [`MNR-EQ-005`](#mnr-eq-005) |

## Problem

$A$ is symmetric of order $n$, given as a product with a vector only. It may be indefinite or singular. $M$ is symmetric positive definite, and $M^{-1}$ can be applied. Wanted is $z$ with $Az=y$. From a start $z_0$, step $k$ gives the vector $z_k$ of $z_0+\operatorname{span}\{M^{-1}r_0,\ldots,(M^{-1}A)^{k-1}M^{-1}r_0\}$, $r_0=y-Az_0$, for which $\lVert M^{-1/2}(y-Az_k)\rVert_2$ is smallest. No root of $M$ is formed.

<a id="mnr-eq-001"></a>
**Equation `MNR-EQ-001`**

$$
\begin{aligned}
\beta_1&=(r_0^{T}M^{-1}r_0)^{1/2},\qquad p_1=r_0/\beta_1\ (r_0\ne0),\qquad p_0=0,\qquad q_k=M^{-1}p_k,\\
\alpha_k&=q_k^{T}Aq_k,\qquad \beta_{k+1}p_{k+1}=Aq_k-\alpha_kp_k-\beta_kp_{k-1}\ (\text{no last term for }k=1),\\
\beta_{k+1}&\ge0\ \text{such that}\ q_{k+1}^{T}p_{k+1}=1 .
\end{aligned}
$$

$T_k$ is the symmetric tridiagonal matrix with $\alpha_1,\ldots,\alpha_k$ on and $\beta_2,\ldots,\beta_k$ beside its diagonal. $\beta_1$ is **no** element of it.

With $c_0=-1$, $s_0=0$, $c_{-1}=s_{-1}=0$ and without the terms in $\beta_k$ for $k=1$:

<a id="mnr-eq-002"></a>
**Equation `MNR-EQ-002`**

$$
\begin{aligned}
\varepsilon_k&=s_{k-2}\beta_k,\qquad \delta_k=s_{k-1}\alpha_k-c_{k-1}c_{k-2}\beta_k,\qquad \bar\gamma_k=-c_{k-1}\alpha_k-s_{k-1}c_{k-2}\beta_k,\\
\gamma_k&=(\bar\gamma_k^2+\beta_{k+1}^2)^{1/2},\qquad c_k=\bar\gamma_k/\gamma_k,\qquad s_k=\beta_{k+1}/\gamma_k .
\end{aligned}
$$

With $\phi_0=\beta_1$ and $d_0=d_{-1}=0$:

<a id="mnr-eq-003"></a>
**Equation `MNR-EQ-003`**

$$
d_k=\frac{q_k-\delta_kd_{k-1}-\varepsilon_kd_{k-2}}{\gamma_k},\qquad z_k=z_{k-1}+\phi_{k-1}c_kd_k,\qquad \phi_k=\phi_{k-1}s_k=\lVert M^{-1/2}(y-Az_k)\rVert_2 .
$$

$\phi_k$ is in another norm than a threshold on the elements of $y-Az$. The residual vector itself follows without a product:

<a id="mnr-eq-004"></a>
**Equation `MNR-EQ-004`**

$$
r_k=y-Az_k=s_k^2r_{k-1}-\phi_kc_kp_{k+1} .
$$

For $\beta_{k+1}=0$ there is no $p_{k+1}$ and the last term is zero.

These are identities of exact arithmetic. A program may use [`MNR-EQ-004`](#mnr-eq-004) to decide when to stop, never to accept a solution.

## End of the space

$\gamma_k=0$ only if $\beta_{k+1}=0$. A zero $\alpha_k$ or a singular $T_k$ on the way does no harm. At $\beta_{k+1}=0$ the space cannot grow:

- $\bar\gamma_k\ne0$: $s_k=0$, and $z_k$ solves the system.
- $\bar\gamma_k=0$: the system has no solution. Step $k$ is **not** made. $z_{k-1}$ already minimizes $\lVert M^{-1/2}(y-Az)\rVert_2$ over all $z$.

If $A$ is singular and the system solvable, the solution from $z_0=0$ satisfies $l^{T}Mz=0$ for every $l$ with $Al=0$: it has the smallest norm $(z^{T}Mz)^{1/2}$. Another $M$ can give another solution; a multiple of $M$ gives the same.

## Ritz values

Let $\theta$ be an eigenvalue of $T_k$ with the normalized eigenvector $u$, $u_k$ its last component, and $v=\sum_jq_ju_j$, so that $v^{T}Mv=1$. The generalized eigenvalues $\lambda$ below are those of $Ax=\lambda Mx$.

<a id="mnr-eq-005"></a>
**Equation `MNR-EQ-005`**

$$
v^{T}Av=\theta,\qquad \min_{\lambda}|\lambda-\theta|\le\beta_{k+1}|u_k| .
$$

$\theta<0$ therefore proves a direction of negative curvature, and $A$ and the pair $(A,M)$ have equally many negative and equally many zero eigenvalues. Nothing follows about directions that are not in the space: no negative Ritz value does **not** show that $A$ is positive definite. A Ritz value near zero alone shows nothing; with a small $\beta_{k+1}|u_k|$ it shows an eigenvalue **near** zero, not a zero. In rounded arithmetic the vectors lose their orthogonality and both statements hold only approximately.
