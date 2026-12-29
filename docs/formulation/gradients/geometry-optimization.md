# Geometry optimization by trust-region BFGS in Cartesian coordinates

**Status: normative (M5 part C; accepted on 2026-12-17).** This document defines
the minimization of an energy $E(\mathsf r)$ with gradient $\mathsf g(\mathsf r)$
over Cartesian nuclear coordinates by a quasi-Newton (BFGS) method with a
trust region, and its convergence test on the largest and RMS force and
displacement (owner decision 5 of 2026-12-11). Coordinates are in bohr,
energies in hartree. Numerical parameters (initial matrix, radii, acceptance
and update constants, thresholds) are design choices in
[`gradients.md`](../../design/gradients.md#optimizer); they are not part of
the mathematics. The derivation is
[`geometry-optimization.md`](../../derivations/gradients/geometry-optimization.md).
Internal coordinates, constraints and transition states are out of scope.
For the second-order energy (M10, part E, proposed on 2026-12-27; in `mahoqc-optimize` since 2026-12-29) $E$ and $\mathsf g$ are the pair named in
[energies and gradients along a path](correlated-paths.md); the equations below do not change.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`OPT-EQ-001`](#opt-eq-001) | External displacement vectors | [`OPT-EQ-001`](#opt-eq-001) |
| [`OPT-EQ-002`](#opt-eq-002) | Projector onto the search subspace | [`OPT-EQ-002`](#opt-eq-002) |
| [`OPT-EQ-003`](#opt-eq-003) | Quadratic model and trust-region step | [`OPT-EQ-003`](#opt-eq-003) |
| [`OPT-EQ-004`](#opt-eq-004) | Ratio of actual to predicted change | [`OPT-EQ-004`](#opt-eq-004) |
| [`OPT-EQ-005`](#opt-eq-005) | BFGS update of the Hessian approximation | [`OPT-EQ-005`](#opt-eq-005) |
| [`OPT-EQ-006`](#opt-eq-006) | Convergence test | [`OPT-EQ-006`](#opt-eq-006) |

## Coordinates and subspace

$\mathsf r\in\mathbb R^{3N_{\mathrm{nuc}}}$ stacks $\mathbf R_1,\ldots,\mathbf R_{N_{\mathrm{nuc}}}$,
atom by atom with $x,y,z$ fastest; $\mathsf g$ is stacked identically. Let
$\mathbf o$ be the centroid, $\mathbf e_{\iota}$ the unit vectors. The
translation and rotation vectors at $\mathsf r$ are, per nucleus $A$,

<a id="opt-eq-001"></a>
**Equation `OPT-EQ-001`**

$$
(\mathsf t_{\iota})_A=\mathbf e_{\iota},\qquad (\mathsf w_{\iota})_A=\mathbf e_{\iota}\times(\mathbf R_A-\mathbf o),\qquad \iota\in\{x,y,z\}.
$$

Let $\Pi_{\mathrm{ext}}$ be the orthogonal projector onto their span (rank 6
in general, 5 for a linear arrangement, 3 for a single nucleus). With symmetry
enabled let $T_g$ be the action of a working-group element on displacements,
$(T_g\mathsf v)_{\pi_g(A)}=Q_g\mathsf v_A$, and $\Pi_{\mathrm{sym}}$ the
orthogonal projector onto the vectors fixed by every $T_g$ (the average of
$T_g$ over a finite group; the common fixed space of the generators for a
continuous group). Without symmetry $\Pi_{\mathrm{sym}}=I$. The two projectors
commute, and

<a id="opt-eq-002"></a>
**Equation `OPT-EQ-002`**

$$
\Pi=(I-\Pi_{\mathrm{ext}})\Pi_{\mathrm{sym}},\qquad \bar{\mathsf g}=\Pi\mathsf g .
$$

$\Pi$ is recomputed at every accepted geometry. All steps lie in the range of
$\Pi$.

## Step

$\mathsf B$ is a symmetric matrix, positive definite on the range of $\Pi$,
approximating the Hessian. At the current point, with trust radius
$\Delta>0$, the step solves

<a id="opt-eq-003"></a>
**Equation `OPT-EQ-003`**

$$
\mathsf p=\arg\min\Big\{\bar{\mathsf g}^{T}\mathsf p+\tfrac12\mathsf p^{T}\mathsf B\mathsf p\ :\ \mathsf p\in\operatorname{range}\Pi,\ \lVert\mathsf p\rVert_2\le\Delta\Big\},\qquad (\Pi\mathsf B\Pi+\eta I)\mathsf p=-\bar{\mathsf g}\ \text{on}\ \operatorname{range}\Pi,
$$

with the unique $\eta\ge0$ such that $\eta=0$ if
$\lVert\mathsf p\rVert_2<\Delta$ and $\lVert\mathsf p\rVert_2=\Delta$
otherwise ([`OPT-EQ-101`](../../derivations/gradients/geometry-optimization.md#opt-eq-101)).
The predicted change is $m(\mathsf p)-m(\mathsf 0)=\bar{\mathsf g}^{T}\mathsf p+\tfrac12\mathsf p^{T}\mathsf B\mathsf p<0$.
After evaluating $E$ at $\mathsf r+\mathsf p$,

<a id="opt-eq-004"></a>
**Equation `OPT-EQ-004`**

$$
\rho=\frac{E(\mathsf r+\mathsf p)-E(\mathsf r)}{\bar{\mathsf g}^{T}\mathsf p+\tfrac12\mathsf p^{T}\mathsf B\mathsf p} .
$$

## Update

With $\mathsf s$ the evaluated step and $\mathsf y=\Pi(\mathsf g(\mathsf r+\mathsf s)-\mathsf g(\mathsf r))$,
where $\Pi$ is the projector at $\mathsf r$, the update is applied when
$\mathsf y^{T}\mathsf s>0$ (subject to the design's margin):

<a id="opt-eq-005"></a>
**Equation `OPT-EQ-005`**

$$
\mathsf B_{+}=\mathsf B-\frac{\mathsf B\mathsf s\mathsf s^{T}\mathsf B}{\mathsf s^{T}\mathsf B\mathsf s}+\frac{\mathsf y\mathsf y^{T}}{\mathsf y^{T}\mathsf s} .
$$

It satisfies $\mathsf B_{+}\mathsf s=\mathsf y$ and keeps positive
definiteness ([`OPT-EQ-105`](../../derivations/gradients/geometry-optimization.md#opt-eq-105))
and the symmetry of $\mathsf B$
([`OPT-EQ-106`](../../derivations/gradients/geometry-optimization.md#opt-eq-106)).

## Convergence

Let $n_c=3N_{\mathrm{nuc}}$, $\bar{\mathsf g}$ the projected gradient at the
current accepted point and $\mathsf p$ the step that
[`OPT-EQ-003`](#opt-eq-003) would take next from it. The optimization has
converged when all four conditions hold:

<a id="opt-eq-006"></a>
**Equation `OPT-EQ-006`**

$$
\max_{k}\lvert\bar g_k\rvert\le\tau_{F,\max},\quad \sqrt{\tfrac{1}{n_c}\textstyle\sum_{k}\bar g_k^{2}}\le\tau_{F,\mathrm{rms}},\quad \max_{k}\lvert p_k\rvert\le\tau_{D,\max},\quad \sqrt{\tfrac{1}{n_c}\textstyle\sum_{k}p_k^{2}}\le\tau_{D,\mathrm{rms}} .
$$

Thresholds are in hartree per bohr ($\tau_F$) and bohr ($\tau_D$). A
converged point is stationary within the range of $\Pi$; with symmetry
enabled it is a stationary point of the full surface by
[`GRD-EQ-007`](hartree-fock-gradients.md#grd-eq-007), but not necessarily a
minimum of it.
