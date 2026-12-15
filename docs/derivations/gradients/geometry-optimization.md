# Derivation of the trust-region BFGS geometry step

M5 part C, independent derivation for review. Use the
[notation](../../formulation/notation.md#nuclear-derivatives-optimization-and-frequencies-proposed),
the [working notes](../../notes/gradients/m5-gradients-notes.md) and the
normative [specification](../../formulation/gradients/geometry-optimization.md).
The method is Cartesian quasi-Newton minimization with a trust region (owner
decision 5). Nothing here is specific to Hartree–Fock: the energy and
gradient are supplied by a provider.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`OPT-EQ-101`](#opt-eq-101) | Optimality conditions of the trust-region subproblem | [`OPT-EQ-101`](#opt-eq-101) |
| [`OPT-EQ-102`](#opt-eq-102) | Step length as a function of the multiplier | [`OPT-EQ-102`](#opt-eq-102) |
| [`OPT-EQ-103`](#opt-eq-103) | Predicted change of the model | [`OPT-EQ-103`](#opt-eq-103) |
| [`OPT-EQ-104`](#opt-eq-104) | Secant property of the update | [`OPT-EQ-104`](#opt-eq-104) |
| [`OPT-EQ-105`](#opt-eq-105) | Curvature of the updated matrix | [`OPT-EQ-105`](#opt-eq-105) |
| [`OPT-EQ-106`](#opt-eq-106) | Commutation of the update with the group action | [`OPT-EQ-106`](#opt-eq-106) |

<a id="subspace"></a>
## Coordinates and the search subspace

The coordinates are the stacked Cartesian positions $\mathsf r\in\mathbb R^{3N_{\mathrm{nuc}}}$
in bohr, the gradient $\mathsf g$ is stacked in the same order, and the
Euclidean inner product is used. By
[`GRD-EQ-006`](../../formulation/gradients/hartree-fock-gradients.md#grd-eq-006)
the exact gradient is orthogonal to the three translations and to the
infinitesimal rotations about the centroid. Moving along them changes
nothing, so the search is restricted to their orthogonal complement. With
symmetry enabled the exact gradient of a symmetric branch is totally
symmetric ([`GRD-EQ-007`](../../formulation/gradients/hartree-fock-gradients.md#grd-eq-007)),
so the search can also be restricted to the fixed space of the group action
$T_g$ on displacements, $(T_g\mathsf v)_{\pi_g(A)}=Q_g\mathsf v_A$. Pulay
(1969), Sec. 5, p. 202, already restricts the relaxation to totally symmetric
coordinates. The translations and rotations about the centroid form a
subspace that every $T_g$ maps into itself, because the centroid is fixed
and $Q_g$ maps axes to axes. Hence the projector onto their complement and
the averaging projector onto the fixed space commute, and their product
$\Pi$ is the orthogonal projector onto the search subspace
[`OPT-EQ-002`](../../formulation/gradients/geometry-optimization.md#opt-eq-002).

Restriction loses nothing at a symmetric stationary point: the full gradient
already lies in the subspace. It can, however, converge to a point that is a
minimum within the subspace and a saddle point of the full surface; only the
harmonic frequencies, computed without symmetry restriction, reveal this.

<a id="trust-region"></a>
## The trust-region subproblem

Let $\mathsf B$ be symmetric and positive definite on the subspace, and work
in an orthonormal basis of the subspace so that $\mathsf B$, $\mathsf g$ and
the step $\mathsf p$ are reduced vectors and matrices (same symbols). The
model $m(\mathsf p)=E+\mathsf g^{T}\mathsf p+\tfrac12\mathsf p^{T}\mathsf B\mathsf p$
is strictly convex and the ball $\lVert\mathsf p\rVert\le\Delta$ is convex
with nonempty interior, so the minimizer exists, is unique, and is
characterized by the Karush–Kuhn–Tucker conditions of the Lagrangian
$m(\mathsf p)+\tfrac12\eta(\lVert\mathsf p\rVert^{2}-\Delta^{2})$:

<a id="opt-eq-101"></a>
**Equation `OPT-EQ-101`**

$$
(\mathsf B+\eta I)\mathsf p=-\mathsf g,\qquad \eta\ge0,\qquad \lVert\mathsf p\rVert\le\Delta,\qquad \eta\big(\Delta-\lVert\mathsf p\rVert\big)=0 .
$$

With the spectral decomposition $\mathsf B=\sum_{k}b_k\mathsf v_k\mathsf v_k^{T}$,
$b_k>0$, the solution of the linear system is

<a id="opt-eq-102"></a>
**Equation `OPT-EQ-102`**

$$
\mathsf p(\eta)=-\sum_{k}\frac{\mathsf v_k^{T}\mathsf g}{b_k+\eta}\mathsf v_k,\qquad \lVert\mathsf p(\eta)\rVert^{2}=\sum_{k}\frac{(\mathsf v_k^{T}\mathsf g)^{2}}{(b_k+\eta)^{2}} .
$$

For $\mathsf g\ne0$ the length is continuous and strictly decreasing on
$\eta\ge0$ and tends to zero. Either the Newton step $\mathsf p(0)$ lies
in the ball, and then $\eta=0$, or there is exactly one $\eta>0$ with
$\lVert\mathsf p(\eta)\rVert=\Delta$. Monotonicity makes bisection on
$\eta$ safe; the bracket $[0,\lVert\mathsf g\rVert/\Delta]$ contains the
root because at its right end every term is at most
$(\mathsf v_k^{T}\mathsf g)^{2}\Delta^{2}/\lVert\mathsf g\rVert^{2}$. Since
$\mathsf B$ is positive definite there is no degenerate ("hard") case. Using
$\mathsf g^{T}\mathsf p=-\mathsf p^{T}(\mathsf B+\eta I)\mathsf p$,

<a id="opt-eq-103"></a>
**Equation `OPT-EQ-103`**

$$
m(\mathsf p)-m(\mathsf 0)=-\tfrac12\mathsf p^{T}\mathsf B\mathsf p-\eta\lVert\mathsf p\rVert^{2}<0\qquad(\mathsf p\ne\mathsf 0),
$$

so every step predicts a decrease. The ratio of the actual to the predicted
change, [`OPT-EQ-004`](../../formulation/gradients/geometry-optimization.md#opt-eq-004),
is close to one when the model describes the surface along the step;
the radius is enlarged when the model is good and the step reached the
boundary, and reduced when the ratio is small. A step with an energy increase
is rejected. These rules use only energies and gradients already computed.

<a id="bfgs"></a>
## The BFGS update

Let $\mathsf s$ be a step and $\mathsf y$ the change of the projected
gradient along it. The update
[`OPT-EQ-005`](../../formulation/gradients/geometry-optimization.md#opt-eq-005)
adds a rank-two correction in the span of $\mathsf B\mathsf s$ and
$\mathsf y$, keeps $\mathsf B_{+}$ symmetric, and satisfies the secant
condition, the finite-difference statement that $\mathsf B_{+}$ reproduces
the observed gradient change:

<a id="opt-eq-104"></a>
**Equation `OPT-EQ-104`**

$$
\mathsf B_{+}\mathsf s=\mathsf B\mathsf s-\mathsf B\mathsf s\frac{\mathsf s^{T}\mathsf B\mathsf s}{\mathsf s^{T}\mathsf B\mathsf s}+\mathsf y\frac{\mathsf y^{T}\mathsf s}{\mathsf y^{T}\mathsf s}=\mathsf y .
$$

For any vector $\mathsf z$,

<a id="opt-eq-105"></a>
**Equation `OPT-EQ-105`**

$$
\mathsf z^{T}\mathsf B_{+}\mathsf z=\Big[\mathsf z^{T}\mathsf B\mathsf z-\frac{(\mathsf z^{T}\mathsf B\mathsf s)^{2}}{\mathsf s^{T}\mathsf B\mathsf s}\Big]+\frac{(\mathsf y^{T}\mathsf z)^{2}}{\mathsf y^{T}\mathsf s} .
$$

The bracket is nonnegative by the Cauchy–Schwarz inequality in the inner
product defined by $\mathsf B$, with equality only for $\mathsf z$ parallel
to $\mathsf s$; for $\mathsf z=\mathsf s$ the last term is $\mathsf y^{T}\mathsf s$.
Hence $\mathsf B_{+}$ is positive definite if and only if
$\mathsf y^{T}\mathsf s>0$ (necessity: $\mathsf s^{T}\mathsf B_{+}\mathsf s=\mathsf y^{T}\mathsf s$).
A trust-region step is not chosen by a line search, so this curvature
condition can fail; the update is then skipped. Compare Fletcher (1970),
Eq. (6), p. 319, written there for the Hessian approximation $\Gamma$ with
$\delta$, $\gamma$ in place of $\mathsf s$, $\mathsf y$, and the positivity
requirement $\delta^{T}\gamma>0$ discussed on p. 318.

If $\mathsf B$ commutes with every $T_g$ and $\mathsf s$, $\mathsf y$ are
fixed by every $T_g$, then, $T_g$ being orthogonal,

<a id="opt-eq-106"></a>
**Equation `OPT-EQ-106`**

$$
T_g\mathsf B\mathsf s\mathsf s^{T}\mathsf B T_g^{T}=\mathsf B\mathsf s\mathsf s^{T}\mathsf B,\qquad T_g\mathsf y\mathsf y^{T}T_g^{T}=\mathsf y\mathsf y^{T},\qquad T_g\mathsf B_{+}T_g^{T}=\mathsf B_{+} .
$$

Starting from a multiple of the identity, every $\mathsf B$ commutes with the
group, and by [`OPT-EQ-102`](#opt-eq-102) every step computed from a
symmetric gradient is symmetric. In exact arithmetic the symmetric
optimization therefore never leaves the symmetric subspace; in finite
precision the step is projected again and the geometry is re-projected at
fixed action ([`SYM-EQ-002`](../../formulation/symmetry/point-groups.md#sym-eq-002))
to remove rounding drift.

<a id="convergence"></a>
## Convergence measures

The four measures of [`OPT-EQ-006`](../../formulation/gradients/geometry-optimization.md#opt-eq-006)
are the largest absolute component and the root mean square of the projected
gradient and of the predicted next step. Schlegel (1982), p. 216, uses the
same four kinds of test with unstated thresholds. The largest component
bounds every single coordinate, the RMS the overall size. Near a minimum with
positive-definite curvature $\mathsf H$, the remaining displacement to the
minimum is approximately $\mathsf H^{-1}\mathsf g$ and the energy excess
$\tfrac12\mathsf g^{T}\mathsf H^{-1}\mathsf g$. The predicted step, however,
is $-\mathsf B^{-1}\bar{\mathsf g}$ (inside the trust region), not
$-\mathsf H^{-1}\bar{\mathsf g}$: the displacement tests guard against soft
modes only where $\mathsf B$ has learned the soft curvature from secant
pairs. If the model overestimates the curvature, a small gradient and a
small predicted next step can pass all four tests far from the minimum.
These are heuristic measures, not error bounds. Harmonic frequencies near
stationarity assess local curvature, not distance to a minimum.

<a id="symbolic-verification"></a>
## Symbolic verification

[`tools/symbolic/verify_optimization.py`](../../../tools/symbolic/verify_optimization.py)
(M5 part C; CTest `symbolic-optimization`) verifies the transformations below
with exact arithmetic (SymPy symbols and rationals), each difference
simplified to zero. Assumptions, stated in the program as well: real
entries; $\mathsf B$ symmetric, and positive definite where positivity is
claimed (checked on exact positive-definite rational instances);
$\mathsf y^{T}\mathsf s>0$ for the update; $\eta\ge0$.

```text
OPT-TR-001

From: OPT-EQ-101
To: OPT-EQ-103
Assumptions: symbolic real symmetric B of order three, symbolic eta and p,
             g defined by (B + eta I) p = -g
Verification: tools/symbolic/verify_optimization.py (exact)
```

```text
OPT-TR-002

From: OPT-EQ-101
To: OPT-EQ-102 (length and its derivative in eta; the bracket end)
Assumptions: B diagonal with positive symbolic entries (eigenbasis), eta >= 0;
             the bracket end |g| / Delta checked on rational instances
Verification: tools/symbolic/verify_optimization.py (exact)
```

```text
OPT-TR-003

From: OPT-EQ-005
To: OPT-EQ-104 and the symmetry of B+
Assumptions: symbolic real symmetric B of order three, symbolic s and y
Verification: tools/symbolic/verify_optimization.py (exact)
```

```text
OPT-TR-004

From: OPT-EQ-005
To: OPT-EQ-105; positive definiteness for y^T s > 0 and s^T B+ s = y^T s
Assumptions: symbolic symmetric B, s, y, z for the identity; exact
             positive-definite rational B with y^T s > 0 for positivity
Verification: tools/symbolic/verify_optimization.py (exact)
```

```text
OPT-TR-005

From: OPT-EQ-005 with T B T^T = B, T s = s, T y = y
To: OPT-EQ-106
Assumptions: T the orthogonal involution exchanging the first two
             coordinates; B, s, y symbolic in the T-invariant form
Verification: tools/symbolic/verify_optimization.py (exact)
```

Deliberate errors in a scratch copy (the last term of the update halved; the
sign of $\eta\lVert\mathsf p\rVert^{2}$ in the predicted change reversed)
each failed checks.
