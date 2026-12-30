# Exchange of frozen orbitals and errors along a path

M10, part E. Independent derivation, proposed on 2026-12-27 by an AI agent, reviewed by a second and corrected after a judgement by a third; accepted by the owner on 2026-12-30. The results are in the [formulation](../../formulation/gradients/correlated-paths.md). It uses linear algebra, Taylor's theorem and the [design of the checks of M5](../../design/gradients.md#branch-consistency); no published equation was taken.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`PTH-EQ-101`](#pth-eq-101) | Symmetric orthonormalization of turned columns | [`PTH-EQ-001`](../../formulation/gradients/correlated-paths.md#pth-eq-001) |
| [`PTH-EQ-102`](#pth-eq-102) | Length of a carried frozen vector in the new space | [`PTH-EQ-003`](../../formulation/gradients/correlated-paths.md#pth-eq-003) |
| [`PTH-EQ-103`](#pth-eq-103) | Residuals of a curve with errors | [`PTH-EQ-004`](../../formulation/gradients/correlated-paths.md#pth-eq-004) |
| [`PTH-EQ-104`](#pth-eq-104) | Slope residual against its own gate | [`PTH-EQ-005`](../../formulation/gradients/correlated-paths.md#pth-eq-005) |
| [`PTH-EQ-105`](#pth-eq-105) | Ratio with errors | [`PTH-EQ-006`](../../formulation/gradients/correlated-paths.md#pth-eq-006) |

## Assumptions

- <a id="pth-as-001"></a>**PTH-AS-001 (sets).** Real orbitals. The columns of $(F_0\ A_0)$ are orthonormal in the old, those of $(F\ A)$ in the new metric, both numbers of orbitals are the same at both geometries, and the projected columns $Y$ are linearly independent.
- <a id="pth-as-002"></a>**PTH-AS-002 (errors).** Along the coordinate the energy of the branch is six times continuously differentiable. (With five derivatives alone the remainder of $R_2$ would be $o(h^5)$ and not $O(h^6)$: for $E=\lvert x\rvert^{11/2}$ at zero $R_2=-\tfrac72h^{11/2}$.) The errors of the values at different points are bounded by one number for the energies and one for the gradient components. Nothing is assumed about their signs or that they are independent.

## Carrying two sets together

Let $V$ be orthogonal and $M=Y^{T}SY$. $(YV)^{T}S(YV)=V^{T}MV$, and $V^{T}M^{1/2}V$ is symmetric, positive and has the square $V^{T}MV$. Since such a root is unique,

<a id="pth-eq-101"></a>
**Equation `PTH-EQ-101`**

$$
YV\,\bigl(V^{T}MV\bigr)^{-1/2}=Y\,M^{-1/2}\,V .
$$

For $V$ with one block for the frozen and one for the active columns, $\tilde F$ and $\tilde A$ turn inside themselves. This is what allows the sets to be given in any orbitals, those of a degenerate level included, and it makes the measure independent of them. The equation holds for every orthogonal $V$; that the guess of M5 carries the occupied orbitals in another basis changes the space spanned by $\tilde F$ and $\tilde A$ together in no way. For ROHF M5 orthonormalizes the closed orbitals first. The span of all occupied orbitals of a spin is again that of $\Pi_SC_{\mathrm{occ}}$.

If each set were orthonormalized for itself, $\tilde F^{T}S\tilde A$ would be $G_F^{-1/2}\,(Y_F^{T}SY_A)\,G_A^{-1/2}$ with $G_F=Y_F^{T}SY_F$ and $G_A=Y_A^{T}SY_A$. This is zero only if $Y_F^{T}SY_A$ is, which does not hold in general, and an unchanged pair of sets could show a mixing.

## The mixing

$(F\ A)$ is orthonormal. For a vector $\mathbf w=\tilde F\mathbf u$ of length one the squares of its components along both new sets add up:

<a id="pth-eq-102"></a>
**Equation `PTH-EQ-102`**

$$
\lVert F^{T}S\mathbf w\rVert^2+\lVert A^{T}S\mathbf w\rVert^2=\lVert(F\ A)^{T}S\mathbf w\rVert^2\ \ge\ c^2 .
$$

The second term is at most $\mu^2$: [`PTH-EQ-003`](../../formulation/gradients/correlated-paths.md#pth-eq-003). For equal spaces the right side is one for every $\mathbf w$; the smallest value of the first term is then one minus the largest of the second. With $\tilde A$ in place of $\tilde F$ the same follows for $A^{T}S\tilde A$ and the other cross block.
That for equal spaces both cross blocks have the **same** norm needs the rows of the overlap as well. Write it as $\bigl(\begin{smallmatrix}P&B\\C&D\end{smallmatrix}\bigr)$ with $P=F^{T}S\tilde F$, $B=F^{T}S\tilde A$, $C=A^{T}S\tilde F$. It is square and orthogonal then: its columns give $P^{T}P=1-C^{T}C$, its rows $PP^{T}=1-BB^{T}$. $P$ is square, so that $P^{T}P$ and $PP^{T}$ have the same eigenvalues, and $B$ and $C$ have the same singular values apart from zeros. If the spaces differ they need not: with $e_1;e_2$ carried and $e_2;e_3$ found, $F^{T}S\tilde A$ is one and $A^{T}S\tilde F$ zero.

The smaller one of the two overlaps of a set with **itself**, the smallest singular values of $P$ and of $D$, is no measure of an exchange. It also falls if an active orbital goes to the virtual space, the third row of the [table](../../formulation/gradients/correlated-paths.md#pth-eq-003): there the overlap of the active set is $\tfrac35$ while that of the frozen set stays one. The limit $1/\sqrt2$ is that of M5 for the whole space, taken over: at equal spaces $\mu>1/\sqrt2$ and an overlap of either set with itself below $1/\sqrt2$ are the same event. It is a choice of the design and follows from no theorem.

## Errors in the branch checks

Expand $E$ and $g=E'$ about $r_0$. With exact values $E_+-E_--2hg_0=\tfrac{h^3}3E'''+\tfrac{h^5}{60}E^{(5)}$, $E_++E_--2E_0=h^2E''+\tfrac{h^4}{12}E''''$ and $\tfrac h2(g_+-g_-)=h^2E''+\tfrac{h^4}6E''''$, each up to $O(h^6)$. The errors enter linearly:

<a id="pth-eq-103"></a>
**Equation `PTH-EQ-103`**

$$
R_1=\tfrac{h^3}3E'''+\alpha_1-2hb_0,\quad R_2=-\tfrac{h^4}{12}E''''+\alpha_2-\tfrac h2(b_+-b_-),\quad\hat t=\lvert h^2E'''+\beta\rvert,\qquad
\begin{aligned}\alpha_1&=a_+-a_-,\\ \alpha_2&=a_++a_--2a_0,\\ \beta&=b_+-2b_0+b_-,\end{aligned}
$$

to the leading orders. $\lvert\alpha_1\rvert\le2\varepsilon_a$, $\lvert\alpha_2\rvert\le4\varepsilon_a$. The bound of $R_2$ follows at once. In the slope check the gradients appear on both sides, and their errors must not be counted twice. By symmetry let $R_1\ge0$. If $E'''\ge0$, use $\hat t\ge h^2E'''+\beta$, if $E'''<0$ use $\hat t\ge0$:

<a id="pth-eq-104"></a>
**Equation `PTH-EQ-104`**

$$
R_1-\tfrac h2\hat t\ \le\ \begin{cases}-\tfrac{h^3}6E'''+\alpha_1-hb_0-\tfrac h2(b_++b_-),&E'''\ge0,\\-\tfrac{h^3}3\lvert E'''\rvert+\alpha_1-2hb_0,&E'''<0,\end{cases}\qquad\text{both}\ \le2\varepsilon_a+2h\varepsilon_b .
$$

The slope gate leaves $4\varepsilon_E+4h\varepsilon_g$ beside $\tfrac h2\hat t$, the curvature gate $16\varepsilon_E+4h\varepsilon_g$ beside $\tfrac14K_4h^4$. With $\varepsilon_a\le2\varepsilon_E$ and $\varepsilon_b\le2\varepsilon_g$ the first is met with equality at worst and the second needs $8\varepsilon_E+2h\varepsilon_g$ only: [`PTH-EQ-005`](../../formulation/gradients/correlated-paths.md#pth-eq-005). Equality occurs on a parabola with $b_+=b_-=b_0$, where $\hat t=0$, and $\alpha_1$ and $-2hb_0$ of the same sign. The conditions are sufficient at these orders. They are not necessary: the errors of the energies enter through $\alpha_1$ and $\alpha_2$ only, which cancel any common error. Those of the gradients enter through $b_0$, $b_+-b_-$ and $\beta$. The truncation term of $R_2$ is at most $\tfrac14K_4h^4$ for $\lvert E''''\rvert\le3K_4$.

$\varepsilon_a$ holds everything in which the energies of separate calculations differ from the curve: rounding, and the effect of the residual at which each SCF stopped. The factors in the gates were calibrated in M5 for Hartree–Fock energies, whose residual enters in second order. With $E_{\mathrm{raw}}$ the second part is of first order, [`RSP-EQ-109`](orbital-response.md#rsp-eq-109) and [`RSP-EQ-119`](rohf-response.md#rsp-eq-119).
*Sizes in binary64,* for a scale of 169 hartree (water): $2\varepsilon_E=1.2\cdot10^{-12}$ hartree and $\tau_{\mathrm S}=1.5\cdot10^{-11}$. A first-order factor of 0.1, as seen in [models](../../notes/mp2/m10-mp2-gradients-notes.md#gradient-drafting), gives $1.5\cdot10^{-12}$, above the limit; twice the square of $\tau_{\mathrm S}$ is $4\cdot10^{-22}$. This is an illustration with a model factor, not a statement on a molecule.

## Ratio of the optimizer

With the errors $a_1$ at the trial and $a_0$ at the start point, $\hat{\Delta E}=\Delta E+a_1-a_0$ and the same step and $\Delta m$

<a id="pth-eq-105"></a>
**Equation `PTH-EQ-105`**

$$
\hat\rho-\rho=\frac{a_1-a_0}{\Delta m} .
$$

$\Delta m$ is computed from the gradient of the start point and the approximate Hessian; its own error belongs to the model and is not part of this statement. If $\Delta m$ changes by $d$, the difference is $(a_1-a_0-\rho d)/(\Delta m+d)$ instead.

<a id="path-checks"></a>
## Transformations and checks

Exact rational arithmetic in [`verify_correlated_paths.py`](../../../tools/symbolic/verify_correlated_paths.py) (CTest `symbolic-correlated-paths`). Orthonormalization and orbitals are constructed so that no root has to be computed; statements on singular values are signs of exact polynomials. Finite evidence for the cases named.

| ID | Transformation | Check |
| --- | --- | --- |
| `PTH-TR-001` | [`PTH-EQ-101`](#pth-eq-101) → [`PTH-EQ-001`](../../formulation/gradients/correlated-paths.md#pth-eq-001) | Three sizes, metric that is not the unit matrix. Control: each set orthonormalized for itself |
| `PTH-TR-002` | [`PTH-EQ-102`](#pth-eq-102) → [`PTH-EQ-002`](../../formulation/gradients/correlated-paths.md#pth-eq-002), [`PTH-EQ-003`](../../formulation/gradients/correlated-paths.md#pth-eq-003) | Eight cases with known values, among them the table and both one-sided ones; random turns, compared by characteristic polynomials; equality for equal spaces, rows and columns; two small steps that add up. Controls: overlap of the sets with themselves; one cross block |
| `PTH-TR-003` | [`PTH-EQ-103`](#pth-eq-103) → [`PTH-EQ-004`](../../formulation/gradients/correlated-paths.md#pth-eq-004) | Polynomials of degree two to four, all signs of the errors, extreme values |
| `PTH-TR-004` | [`PTH-EQ-104`](#pth-eq-104) → [`PTH-EQ-005`](../../formulation/gradients/correlated-paths.md#pth-eq-005) | Both gates for all signs at the limit; each gate alone on both sides of equality, with a third derivative and with errors of the gradients. Controls: one part in a thousand more on a parabola; the sizes of the example |
| `PTH-TR-005` | [`PTH-EQ-105`](#pth-eq-105) → [`PTH-EQ-006`](../../formulation/gradients/correlated-paths.md#pth-eq-006) | Each pair of errors with its sign; extreme values; a step refused by errors alone |
