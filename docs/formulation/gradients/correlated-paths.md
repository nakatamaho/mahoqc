# Energies, gradients and frozen sets along a path

M10, part E. Proposed on 2026-12-27 by an AI agent, reviewed by a second and corrected after a judgement by a third; accepted by the owner on 2026-12-30. Library code exists since 2026-12-29, and so does `method.correlation` in [`mahoqc-optimize`](../../manual/mahoqc-optimize.md#optimization-with-mp2) and [`mahoqc-frequencies`](../../manual/mahoqc-frequencies.md#frequencies-with-mp2). It defines what a geometry optimization or a finite-difference Hessian needs from a correlated energy beyond [M5](geometry-optimization.md): which energy goes with the gradient, how a change of the frozen set is measured, and which errors of separate calculations the tests of M5 cover.
See the [derivation](../../derivations/gradients/correlated-paths.md), the [notation](../notation.md#m10-path-notation), the [design](../../design/mp2-gradients.md#paths) and the [verification plan](../../verification/mp2-gradients.md#part-e). Lengths are in bohr, energies in hartree.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`PTH-EQ-001`](#pth-eq-001) | Frozen and active orbitals carried to a new geometry | [`PTH-EQ-001`](#pth-eq-001) |
| [`PTH-EQ-002`](#pth-eq-002) | Mixing of the frozen with the active set | [`PTH-EQ-002`](#pth-eq-002) |
| [`PTH-EQ-003`](#pth-eq-003) | Mixing, overlap of the whole space and of the sets | [`PTH-EQ-003`](#pth-eq-003) |
| [`PTH-EQ-004`](#pth-eq-004) | Effect of errors on the branch gates | [`PTH-EQ-004`](#pth-eq-004) |
| [`PTH-EQ-005`](#pth-eq-005) | Errors that the gates cover | [`PTH-EQ-005`](#pth-eq-005) |
| [`PTH-EQ-006`](#pth-eq-006) | Error of the ratio in the optimizer | [`PTH-EQ-006`](#pth-eq-006) |

## Energy and gradient

At every geometry the pair $(E_{\mathrm{rc}},\mathbf g)$ is used: the energy corrected for the SCF residual, [`RSP-EQ-011`](orbital-response.md#rsp-eq-011) or for ROHF [`RSP-EQ-019`](rohf-response.md#rsp-eq-019), and the gradient [`RSP-EQ-020`](correlated-gradients.md#rsp-eq-020). They take the places of $E$ and $\mathsf g$ in [`OPT-EQ-002`](geometry-optimization.md#opt-eq-002) to [`OPT-EQ-006`](geometry-optimization.md#opt-eq-006) and of $\mathsf g$ in [`FRQ-EQ-001`](harmonic-frequencies.md#frq-eq-001); these equations and their IDs do not change.
$E_{\mathrm{raw}}=E_{\mathrm{HF}}+E^{(2)}$ remains the reported MP2 energy. All energies that are compared with each other are of the same kind.

The derivative exists along the path under the [assumptions of the response](../../derivations/gradients/orbital-response.md#assumptions), for ROHF [its own](../../derivations/gradients/rohf-response.md#assumptions); among them are retained and frozen sets that change differentiably. If the frozen set jumps, the energy can jump; two sets can also give the same correlation energy by chance.

## Change of the frozen set

For one spin let the columns of $F_0$ be the frozen and those of $A_0$ the active occupied orbitals at the old geometry, orthonormal there; for ROHF the [semicanonical ones](../cc/cc.md#cc-eq-027) of the spin. $S$ is the overlap at the new geometry, $X$ an orthonormal frame of its retained space and $\Pi_S=XX^{T}S$. The two sets are carried **together**:

<a id="pth-eq-001"></a>
**Equation `PTH-EQ-001`**

$$
Y=\Pi_S\,(F_0\ \ A_0),\qquad(\tilde F\ \ \tilde A)=Y\,(Y^{T}SY)^{-1/2} .
$$

$Y^{T}SY$ must be regular. The space spanned is that of the carried guess of M5. $\tilde F$ and $\tilde A$ are orthonormal and orthogonal to each other. Turns of the orbitals inside $F_0$ and inside $A_0$ turn $\tilde F$ and $\tilde A$ inside themselves. Two separate orthonormalizations would not keep the sets orthogonal.

With the frozen and active orbitals $F$, $A$ found at the new geometry the **mixing** of the spin is

<a id="pth-eq-002"></a>
**Equation `PTH-EQ-002`**

$$
\mu=\max\bigl(\lVert F^{T}S\tilde A\rVert_2,\ \lVert A^{T}S\tilde F\rVert_2\bigr),\qquad0\le\mu\le1 ,
$$

the largest singular value of both cross blocks. It is defined if the spin has frozen **and** active occupied orbitals, and it does not depend on the orbitals inside the sets. Both blocks are needed: if an orbital leaves the occupied space, one can be zero and the other one. Let $c$ be the smallest singular value of $(F\ A)^{T}S(\tilde F\ \tilde A)$, the overlap of the whole occupied spaces used in M5. For every unit vector $\mathbf u$ of coefficients of $\tilde F$

<a id="pth-eq-003"></a>
**Equation `PTH-EQ-003`**

$$
\lVert F^{T}S\tilde F\mathbf u\rVert^2\ \ge\ c^2-\mu^2 ,
$$

and if the occupied space is unchanged, $c=1$, the square of the smallest singular value of $F^{T}S\tilde F$ **is** $1-\mu^2$, and so is that of $A^{T}S\tilde A$. For one frozen orbital turned by an angle in the occupied space $\mu$ is the sine of the angle, and $\mu>1/\sqrt2$ says that the new frozen orbital lies nearer to the old active ones than to the old frozen one.

| Old $F$; $A$ | New $F$; $A$ | $c$ | $\mu$ | Event |
| --- | --- | ---: | ---: | --- |
| $e_1$; $e_2$ | $e_1$; $e_2$ | 1 | 0 | None |
| | $e_2$; $e_1$ | 1 | 1 | Exchange |
| | $e_1$; $\tfrac35e_2+\tfrac45e_3$ | $\tfrac35$ | 0 | Loss to the virtual space, no exchange |
| | $e_2$; $e_3$ | 0 | 1 | Both |

$\mu$ measures the exchange between the two sets and nothing else. A loss to the virtual space is seen by $c$. A small $\mu$ proves nothing about the path: many steps with a small one can add up to an exchange, and a change of the branch that keeps both sets is not seen.

## Errors of separate calculations

At the points $r_0$, $r_0\pm h$ of one coordinate let the energies have the errors $a_0,a_{\pm}$ and the gradient components along the coordinate $b_0,b_{\pm}$, with $\lvert a\rvert\le\varepsilon_a$ and $\lvert b\rvert\le\varepsilon_b$, of any sign. The exact energy is six times continuously differentiable along the coordinate. $R_1=E_+-E_--2hg_0$ and $R_2=E_++E_--2E_0-\tfrac h2(g_+-g_-)$ are the residuals of the [branch checks](../../design/gradients.md#branch-consistency) of M5 and $\hat t=\lvert g_+-2g_0+g_-\rvert$.

<a id="pth-eq-004"></a>
**Equation `PTH-EQ-004`**

$$
\begin{aligned}
R_1&=\tfrac{h^3}3E'''+(a_+-a_-)-2hb_0+O(h^5),\\
R_2&=-\tfrac{h^4}{12}E''''+(a_++a_--2a_0)-\tfrac h2(b_+-b_-)+O(h^6),\\
\hat t&=\bigl\lvert h^2E'''+b_+-2b_0+b_-\bigr\rvert+O(h^4) .
\end{aligned}
$$

To the orders written, $\lvert R_1\rvert-\tfrac h2\hat t\le2\varepsilon_a+2h\varepsilon_b$ and $\lvert R_2\rvert\le\tfrac{h^4}{12}\lvert E''''\rvert+4\varepsilon_a+h\varepsilon_b$. The gates of M5 are $\tfrac h2\hat t+4\varepsilon_E+4h\varepsilon_g$ and $16\varepsilon_E+4h\varepsilon_g+\tfrac14K_4h^4$, with the energy resolution $\varepsilon_E$ and the scale $\varepsilon_g$ of the gradient noise. On a smooth curve with $\lvert E''''\rvert\le3K_4$ both are therefore passed, to the orders written, if

<a id="pth-eq-005"></a>
**Equation `PTH-EQ-005`**

$$
\varepsilon_a\le2\varepsilon_E\qquad\text{and}\qquad\varepsilon_b\le2\varepsilon_g .
$$

The condition is **sufficient** and not necessary: an energy error that is the same at all three points cancels, however large it is. For the slope neither bound can be raised while the other stands at its limit: on a parabola there are then errors within the bounds, those of the worst signs, that fail. Other errors beyond the limit pass. Nothing is said about curves that jump, and the terms left out must be small for the step in use.

*Consequence.* $E_{\mathrm{raw}}$ has an error of **first** order in the SCF residual, to first order the number $E_{\mathrm{raw}}-E_{\mathrm{rc}}$ that every calculation knows. Nothing keeps it below $2\varepsilon_E$, since $\varepsilon_E$ covers rounding only. The error of $E_{\mathrm{rc}}$ is of the orders $r_{\mathrm F}^2$ and $r_{\mathrm F}s_z$. Both statements are [orders and not bounds](orbital-response.md#finite-residual); near a singular response matrix the factors grow without limit and [`PTH-EQ-005`](#pth-eq-005) can fail for either energy.

The gradient keeps an error of first order in **both** residuals. Its scale is $\varepsilon_g=c_{\mathrm S}\tau_{\mathrm S}+c_{\mathrm R}\tau_{\mathrm R}$ of the [design](../../design/mp2-gradients.md#gradient-noise). The Hartree–Fock value $\tau_{\mathrm S}$ alone would leave out the response equation.

For the optimizer let $\Delta m<0$ be the predicted and $\Delta E$ the actual change of a step. At a fixed step and a fixed $\Delta m$, with errors of both energies and without the rounding of the quotient, the computed ratio $\hat\rho$ of [`OPT-EQ-004`](geometry-optimization.md#opt-eq-004) differs from $\rho=\Delta E/\Delta m$ by at most

<a id="pth-eq-006"></a>
**Equation `PTH-EQ-006`**

$$
\lvert\hat\rho-\rho\rvert\le\frac{2\varepsilon_a}{\lvert\Delta m\rvert} .
$$

The ratio is formed for $\lvert\Delta m\rvert>\varepsilon_E$ only. An error of the energies that is not small against $\varepsilon_E$ can then turn an acceptable step into a refused one. Repeated refusals reduce the trust radius; if a force test still fails, the run can end with a collapsed radius, or before that at its limit of iterations.
