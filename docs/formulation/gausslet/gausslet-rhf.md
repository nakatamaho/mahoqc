# Closed-shell Hartree–Fock in the product basis of gausslets

G3 specification, 2026-12-28, accepted by the owner the same day ([owner decisions](../../notes/gausslet/g3-gausslet-rhf-notes.md#owner-decisions)). It continues the [specification of G2](product-basis.md). See
[notation](../notation.md#gausslet-rhf-notation),
[notes and sources](../../notes/gausslet/g3-gausslet-rhf-notes.md),
[derivation](../../derivations/gausslet/gausslet-rhf.md),
[design](../../design/gausslet-rhf.md) and
[verification plan](../../verification/gausslet-rhf.md).
Everything is real. Lengths are in bohr, energies in hartree. The metric is the identity by [`GPB-EQ-002`](product-basis.md#gpb-eq-002).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`GRH-EQ-001`](#grh-eq-001) | Occupied orbitals and their charges | [`GRH-EQ-001`](#grh-eq-001) |
| [`GRH-EQ-002`](#grh-eq-002) | Closed-shell energy with the two-index interaction | [`GRH-EQ-002`](#grh-eq-002) |
| [`GRH-EQ-003`](#grh-eq-003) | Interaction operator with site charges, and its one-body term | [`GRH-EQ-003`](#grh-eq-003) |
| [`GRH-EQ-004`](#grh-eq-004) | Action of the Fock operator | [`GRH-EQ-004`](#grh-eq-004) |
| [`GRH-EQ-005`](#grh-eq-005) | Residual and stationarity | [`GRH-EQ-005`](#grh-eq-005) |
| [`GRH-EQ-006`](#grh-eq-006) | Closed shell in a small trial space | [`GRH-EQ-006`](#grh-eq-006) |
| [`GRH-EQ-007`](#grh-eq-007) | New directions of the trial space | [`GRH-EQ-007`](#grh-eq-007) |
| [`GRH-EQ-008`](#grh-eq-008) | Starting functions | [`GRH-EQ-008`](#grh-eq-008) |
| [`GRH-EQ-009`](#grh-eq-009) | Convergence test and estimate of the energy error | [`GRH-EQ-009`](#grh-eq-009) |
| [`GRH-EQ-010`](#grh-eq-010) | One occupied spin orbital | [`GRH-EQ-010`](#grh-eq-010) |
| [`GRH-EQ-011`](#grh-eq-011) | Share of basis and box | [`GRH-EQ-011`](#grh-eq-011) |

## Energy

The $N_{\rm e}=2n_o$ electrons occupy $n_o$ orbitals in pairs. $C$ has the columns $c_1,\dots,c_{n_o}$ of length $N$. The product of two orbitals is represented by its charges on the sites:

<a id="grh-eq-001"></a>
**Equation `GRH-EQ-001`**

$$
c_a\cdot c_b=\delta_{ab},\qquad q^{ab}_{\mathbf i}=c_{\mathbf ia}c_{\mathbf ib},\qquad n_{\mathbf i}=2\sum_{a=1}^{n_o}q^{aa}_{\mathbf i},\qquad \sum_{\mathbf i}n_{\mathbf i}=N_{\rm e}.
$$

With $h$ of [`GPB-EQ-004`](product-basis.md#gpb-eq-004), $\mathcal V=W^{-1}MW^{-1}$ of [`GPB-EQ-006`](product-basis.md#gpb-eq-006) and the nuclear repulsion $E_{\rm nuc}$:

<a id="grh-eq-002"></a>
**Equation `GRH-EQ-002`**

$$
F_{\rm d}(C)=E_{\rm nuc}+2\sum_ac_a\cdot hc_a+\sum_{a,b}\left\{2q^{aa}\cdot\mathcal Vq^{bb}-q^{ab}\cdot\mathcal Vq^{ab}\right\},\qquad
q\cdot\mathcal Vq'=\frac qw\cdot M\frac{q'}w .
$$

$M$ is made of the stored **undivided** factors $P$, and the weights divide on both sides. This is [`RHF-EQ-001`](../scf/hartree-fock.md#rhf-eq-001) for $S=1$ and
$(\mathbf i\mathbf j|\mathbf k\mathbf l)=\delta_{\mathbf i\mathbf j}\delta_{\mathbf k\mathbf l}\mathcal V_{\mathbf i\mathbf k}$. Only the interaction uses the diagonal rule; $h$ is complete.
$F$ without an index is the same functional with the complete integrals [`GPB-EQ-010`](product-basis.md#gpb-eq-010), and $F_{\rm d}(C)-F(C)=\Delta E_{\rm d}(C)$ by [`GPB-EQ-009`](product-basis.md#gpb-eq-009).

**The one-body term of the self-interaction.** Let $\hat n_{\mathbf i}$ count the electrons on site $\mathbf i$ and $D^\sigma=C^\sigma(C^\sigma)^{\mathsf T}$ be the density matrix of one spin of a determinant. Then

<a id="grh-eq-003"></a>
**Equation `GRH-EQ-003`**

$$
\begin{aligned}
\hat V&=\tfrac12\sum_{\mathbf i\mathbf k\sigma\sigma'}\mathcal V_{\mathbf i\mathbf k}\hat a^\dagger_{\mathbf i\sigma}\hat a^\dagger_{\mathbf k\sigma'}\hat a_{\mathbf k\sigma'}\hat a_{\mathbf i\sigma}
=\tfrac12\hat n\cdot\mathcal V\hat n-\tfrac12\sum_{\mathbf i}\mathcal V_{\mathbf i\mathbf i}\hat n_{\mathbf i},\\
\langle\hat V\rangle&=\tfrac12n\cdot\mathcal Vn-\tfrac12\sum_\sigma\sum_{\mathbf i\mathbf k}\mathcal V_{\mathbf i\mathbf k}(D^\sigma_{\mathbf i\mathbf k})^2 .
\end{aligned}
$$

In the second line the one-body term is **already used up**. On one site the fluctuation $\langle\hat n_{\mathbf i}^2\rangle-n_{\mathbf i}^2$ is $\sum_\sigma[D^\sigma_{\mathbf i\mathbf i}-(D^\sigma_{\mathbf i\mathbf i})^2]$ by [`GRH-EQ-101`](../../derivations/gausslet/gausslet-rhf.md#grh-eq-101). The one-body term cancels its linear part; the quadratic part stays and is the term $\mathbf i=\mathbf k$ of the exchange sum.
Therefore [`GRH-EQ-002`](#grh-eq-002) contains the exchange sum and **no** further one-body term, and $h$ is not changed. A program that treats $\hat n\cdot\mathcal V\hat n$ as an operator, for a correlated method, needs the term.

## Fock operator and stationarity

The Fock operator $F_C$ is the derivative of exactly this functional: $\partial F_{\rm d}/\partial c_{\mathbf ia}=4(F_Cc_a)_{\mathbf i}$ at fixed other coefficients. With $\circ$ for the product element by element, for any vector $x$

<a id="grh-eq-004"></a>
**Equation `GRH-EQ-004`**

$$
F_Cx=hx+\varphi\circ x-\sum_{b}c_b\circ\mathcal V(c_b\circ x),\qquad \varphi=\mathcal Vn .
$$

The Coulomb operator is diagonal, the exchange operator is not. On the occupied orbitals $\mathcal V$ acts on the $n_o(n_o+1)/2$ charges $q^{ab}$, $a\ge b$, each once, for Coulomb and exchange together; on every other vector $n_o$ times more. No matrix of order $N$ is formed.

<a id="grh-eq-005"></a>
**Equation `GRH-EQ-005`**

$$
\epsilon_{ab}=c_a\cdot F_Cc_b,\qquad r_a=F_Cc_a-\sum_bc_b\epsilon_{ba},\qquad \|\mathcal R\|=\Bigl(\sum_a\|r_a\|^2\Bigr)^{1/2}.
$$

$\mathcal R=(r_1,\dots,r_{n_o})$ is the collection of the residual vectors, and the inner product of two collections is $\mathcal R\cdot\mathcal R'=\sum_ar_a\cdot r'_a$.
$C$ is stationary under the constraint [`GRH-EQ-001`](#grh-eq-001) exactly if all $r_a=0$. A rotation among the occupied orbitals changes neither $F_{\rm d}$ nor $\|\mathcal R\|$.
Stationary does not mean minimal, see [below](#minimum).

## Solution

Let $\mathcal X$ be an $N\times m$ matrix with orthonormal columns $x_p$, $m\ge n_o$, the *trial space*. For $C=\mathcal XY$ the functional becomes an ordinary closed-shell problem of order $m$ with the metric 1:

<a id="grh-eq-006"></a>
**Equation `GRH-EQ-006`**

$$
\min_{Y^{\mathsf T}Y=1}F_{\rm d}(\mathcal XY),\qquad h^{\mathcal X}_{pq}=x_p\cdot hx_q,\qquad (pq|rs)^{\mathcal X}=(x_p\circ x_q)\cdot\mathcal V(x_r\circ x_s).
$$

It is [`RHF-EQ-001`](../scf/hartree-fock.md#rhf-eq-001) with these integrals and is treated as such, from the orbitals of the previous space. The restriction is the only change: every $F_{\rm d}(\mathcal XY)$ is the value of the full functional for the orbitals $\mathcal XY$. Then the residuals of the solution in the full space extend the space:

<a id="grh-eq-007"></a>
**Equation `GRH-EQ-007`**

$$
\mathcal X\leftarrow\operatorname{orth}\left[\mathcal X,g_1,\dots,g_{n_o}\right],\qquad g_a=(T+\tau_a)^{-1}r_a,\qquad \tau_a=\max(-\epsilon_{aa},\tau_{\min}),
$$

with the inverse [`GPB-EQ-008`](product-basis.md#gpb-eq-008). $\min$ states the aim. What a solver of the small problem finds is a stationary point $Y$, not certainly the lowest one.

*What is guaranteed*, in exact arithmetic: if $Y$ is stationary in the space, all $r_a$ are orthogonal to $\mathcal X$. If they are not all zero, $r_a\cdot g_a>0$ for some $a$, because the inverse is positive. So this $g_a$ does not lie in the space, and $F_{\rm d}$ falls in first order along **minus** its part outside (the slope along plus is $4r_a\cdot g_a$). A lower point therefore exists in the extended space, but no iteration is certain to find it. That the energy does not rise is **tested** at every update and not assumed.
$g_a$ and $\tau_{\min}>0$ influence only the path. The start is a space of simple functions, for example $f(\mathbf r)=e^{-\zeta_{\rm start}|\mathbf r-\mathbf R_A|}$, with

<a id="grh-eq-008"></a>
**Equation `GRH-EQ-008`**

$$
x_{\mathbf i}\propto w_{\mathbf i}f(\mathbf r_{\mathbf i}),
$$

orthonormalized. Nuclei and exponents $\zeta_{\rm start}$ are chosen by the caller. $\zeta_{\rm start}$ multiplies a distance and is in $\mathrm{bohr}^{-1}$, unlike the Gaussian exponents $\zeta$ in $\mathrm{bohr}^{-2}$. A start with every symmetry of the molecule remains in the symmetric space up to rounding.

<a id="grh-eq-009"></a>
**Equation `GRH-EQ-009`**

$$
\|\mathcal R\|\le\tau_{\mathcal R},\qquad
\eta_{\rm c}=2\sum_ar_a\cdot(T+\tau_a)^{-1}r_a,\qquad
F_{\rm d}(C)-F_{\rm d}^{\rm min}\approx2\,\mathcal R\cdot\mathcal H^{-1}\mathcal R\le\frac{2}{\lambda_1}\|\mathcal R\|^2 .
$$

The solution is *converged* if the first relation holds for the residual **computed** from the returned orbitals. This says that the computed residual is small, and nothing more: rounding can hide a part of it, and other solutions may exist. $\eta_{\rm c}$ is a cheap estimate of the energy error with a model of $\mathcal H$, the projected derivative of the residual
[`GRH-EQ-103`](../../derivations/gausslet/gausslet-rhf.md#grh-eq-103), which is a quarter of the matrix of the second derivatives; $\lambda_1>0$ is its smallest eigenvalue. The last part holds to second order in $\mathcal R$ and for a local minimum next to $C$ only. Both are **estimates**.

<a id="minimum"></a>
**Stationary point and minimum.** At a stationary point $\lambda_1>0$ means a local minimum among real closed-shell determinants of the basis. It excludes neither a lower minimum elsewhere nor a lower determinant with other spin orbitals. A stationary point can also belong to the wrong occupied orbitals: without interaction every set of eigenvectors of $h$ has the residual zero, and a start that is orthogonal to the lowest one by symmetry never finds it. The residual cannot show this; other starts can.
If $\mathcal V_{\mathbf i\mathbf k}\ge0$ for all pairs of sites, $F_{\rm d}$ is not below the energy of independent electrons, [`GRH-EQ-105`](../../derivations/gausslet/gausslet-rhf.md#grh-eq-105). This floor is far below the Hartree–Fock energy and does not exclude a false state between the two.

## One occupied spin orbital

Let one spin orbital $c$ be occupied, as in neutral hydrogen. Its Coulomb and exchange operators act on a vector $x$ as

<a id="grh-eq-010"></a>
**Equation `GRH-EQ-010`**

$$
\left[(J-K)x\right]_{\mathbf i}=x_{\mathbf i}\left[\mathcal V(c\circ c)\right]_{\mathbf i}-c_{\mathbf i}\left[\mathcal V(c\circ x)\right]_{\mathbf i},\qquad (J-K)c=0 .
$$

The cancellation for $x=c$ is an identity for **every** matrix $\mathcal V$, so also with the diagonal rule. The energy is $c\cdot hc$, and its error is that of the one-electron problem alone. What the rule leaves: $J$ and $K$ each have an error, both the same; and $(J-K)x$ for $x\ne c$, which touches empty orbitals only.
This is a control. It is not a closed-shell calculation, and [`GRH-EQ-002`](#grh-eq-002) does not apply to one electron.

<a id="shares"></a>
## Shares of the error

$E_{\rm d}$ is the **computed** energy with the stored sum, $C_{\rm d}$ **one** orthonormal representative of its orbitals, the same in every row, $E_{\rm d}'$ the computed energy with a finer and longer sum, and $E_{\rm ref}$ the Hartree–Fock energy for $1/r$ and the same positions. $F_{\rm d}$ and $F$ belong to exact arrays of the stored sum, $F_{1/r}$ is $F$ with the kernel $1/r$, all in the same finite space. $E_{\rm d}-E_{\rm ref}$ is the sum of four exact differences, each in one share:

| Exact difference | Share | Computed for it | Estimated |
| --- | --- | --- | --- |
| $E_{\rm d}-F_{\rm d}(C_{\rm d})$: arrays, arithmetic, change to $C_{\rm d}$ | rest | changes of $E_{\rm d}$ with finer settings | metric in normalization and kinetic form, rounding |
| $F_{\rm d}(C_{\rm d})-\min F$ | diagonal rule | $\Delta E_{\rm d}(C_{\rm d})$, uncertainty $U$ | $\varrho$ of [`GRH-EQ-108`](../../derivations/gausslet/gausslet-rhf.md#grh-eq-108), which includes the convergence |
| $\min F-\min F_{1/r}$: the sum | rest | changes of $E_{\rm d}$ with a finer sum | – |
| $\min F_{1/r}-E_{\rm ref}$ | basis and box | $\Delta E_{\rm b}$ | $u_{\rm b}$ |

<a id="grh-eq-011"></a>
**Equation `GRH-EQ-011`**

$$
\Delta E_{\rm b}=E_{\rm d}'-\Delta E_{\rm d}(C_{\rm d})-E_{\rm ref},\qquad
\left|\Delta E_{\rm b}\right|+u_{\rm b}+\sigma_B+\sigma_\ell\le0.4\ \text{mEh}.
$$

$\Delta E_{\rm b}$ is a **proxy** for the last row. It also contains the errors of arrays and arithmetic of $E_{\rm d}'$, the relaxation, what the finer sum still differs from $1/r$, and the change of the error of the rule with the sum. The last two are not measured; the bracket is their **estimate**, no bound, because an error common to both sums does not show in it:

- $u_{\rm b}=U+\varrho_++u_{\rm ref}+u(E_{\rm d}')+\left[|E_{\rm d}'-E_{\rm d}|+u(E_{\rm d}')+u(E_{\rm d})\right]$, with $u_{\rm ref}$ of the reference and $u(E)=u_E(E)+c(E)$: the estimate [`GRH-EQ-107`](../../derivations/gausslet/gausslet-rhf.md#grh-eq-107) of the arrays, and rounding and convergence. $E_{\rm d}'$ counts as a value and as an end of the difference.
- $\sigma_B$ and $\sigma_\ell$, the absolute changes with a doubled margin and with $\ell=3$, are **reserves**: $\Delta E_{\rm b}$ contains margin and spacing already, and they are added on purpose as in G2.

All limits are those of the [promotion table](../../verification/gausslet-integrals.md#promotion).
