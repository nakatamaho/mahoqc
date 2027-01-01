# Product basis of mapped gausslets: derivations

G2, 2026-12-26 (reviewed and accepted by the owner on 2026-12-26). See the
[notes](../../notes/gausslet/g2-product-basis-notes.md),
[notation](../../formulation/notation.md#product-gausslet-notation),
[normative results](../../formulation/gausslet/product-basis.md),
[design](../../design/gausslet-product.md) and
[verification plan](../../verification/gausslet-product.md).
All derivations are MahoQC's own, from the results of G1 and elementary analysis. Exact steps are checked by the
[symbolic program](../../../tools/symbolic/verify_product_gausslet.py).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`GPB-EQ-101`](#gpb-eq-101) | Error of a product of three factors | [`GPB-EQ-101`](#gpb-eq-101) |
| [`GPB-EQ-102`](#gpb-eq-102) | Norms of the factors and of their errors | [`GPB-EQ-102`](#gpb-eq-102) |
| [`GPB-EQ-103`](#gpb-eq-103) | Error of the attraction from its factors | [`GPB-EQ-004`](../../formulation/gausslet/product-basis.md#gpb-eq-004) |
| [`GPB-EQ-104`](#gpb-eq-104) | Error of the Gaussian sum in the attraction, short range included | [`GPB-EQ-004`](../../formulation/gausslet/product-basis.md#gpb-eq-004) |
| [`GPB-EQ-105`](#gpb-eq-105) | Lower limit of a computed one-electron energy | [`GPB-EQ-002`](../../formulation/gausslet/product-basis.md#gpb-eq-002) |
| [`GPB-EQ-106`](#gpb-eq-106) | Error of the interaction from its factors | [`GPB-EQ-006`](../../formulation/gausslet/product-basis.md#gpb-eq-006) |
| [`GPB-EQ-107`](#gpb-eq-107) | Error of the interaction, weights included | [`GPB-EQ-007`](../../formulation/gausslet/product-basis.md#gpb-eq-007) |
| [`GPB-EQ-108`](#gpb-eq-108) | Error of the Gaussian sum for signed densities | [`GPB-EQ-006`](../../formulation/gausslet/product-basis.md#gpb-eq-006) |
| [`GPB-EQ-109`](#gpb-eq-109) | Difference of the two self-consistent minima | [`GPB-EQ-009`](../../formulation/gausslet/product-basis.md#gpb-eq-009) |
| [`GPB-EQ-110`](#gpb-eq-110) | Product of two orbitals as a sum of Gaussians | [`GPB-EQ-010`](../../formulation/gausslet/product-basis.md#gpb-eq-010) |
| [`GPB-EQ-111`](#gpb-eq-111) | Rounding of a factored action, also with the computed positive sum | [`GPB-EQ-005`](../../formulation/gausslet/product-basis.md#gpb-eq-005) |
| [`GPB-EQ-112`](#gpb-eq-112) | One electron and two nuclei in separated coordinates | [`GPB-EQ-112`](#gpb-eq-112) |
| [`GPB-EQ-113`](#gpb-eq-113) | Cut of the amplitudes in the complete integrals | [`GPB-EQ-010`](../../formulation/gausslet/product-basis.md#gpb-eq-010) |
| [`GPB-EQ-114`](#gpb-eq-114) | Error of the one-electron form, metric included | [`GPB-EQ-002`](../../formulation/gausslet/product-basis.md#gpb-eq-002) |

<a id="merging"></a>
## Merged centers

By [`GCM-EQ-102`](mapped-integrals.md#gcm-eq-102) other centers only reduce the spacing. If $B$ was merged into the center of $A$ with $c_A\le c_B$, the spacing at the
projection of $B$ is therefore at most $\gamma\sqrt{d^2+c_A^2}$ with $d\le c_B/4$, thus at most $\gamma c_B\sqrt{17/16}<1.031\,\gamma c_B$. Any map gives an orthonormal set, so no operator changes.

## Errors of the factors

<a id="gpb-as-001"></a>
**GPB-AS-001.** Hats denote computed arrays. Each computed factor has a known bound $e$ of the error of its elements. In practice $e$ is the total estimate of the record of G1 times its scale. Such a number is a verified **estimate**.
The equations below are bounds *under this assumption*, and their results are estimates to the same degree.

**GPB-TR-001.** *Three factors.* Let $|a_\nu-\hat a_\nu|\le e_\nu$ for $\nu=1,2,3$. In the telescoping sum
$\prod a-\prod\hat a=\sum_\nu(\prod_{\nu'<\nu}\hat a_{\nu'})(a_\nu-\hat a_\nu)(\prod_{\nu'>\nu}a_{\nu'})$ insert $|a_{\nu'}|\le|\hat a_{\nu'}|+e_{\nu'}$:

<a id="gpb-eq-101"></a>
**Equation `GPB-EQ-101`**

$$
\left|\prod_{\nu=1}^3a_\nu-\prod_{\nu=1}^3\hat a_\nu\right|
\le\sum_{\nu=1}^3e_\nu\prod_{\nu'<\nu}|\hat a_{\nu'}|\prod_{\nu'>\nu}\left(|\hat a_{\nu'}|+e_{\nu'}\right)
=\prod_{\nu=1}^3\left(|\hat a_\nu|+e_\nu\right)-\prod_{\nu=1}^3|\hat a_\nu| .
$$

The total does not depend on the order of the factors; only its division among them does. All cross terms are contained, each once, in the term of the **earlier** factor. For two factors this is the
convention of [`GIN-EQ-111`](mapped-integrals.md#gin-eq-111). The same holds for operator norms, because the norm of a Kronecker product is the product of the norms. Write $\mathcal D(a,e)$ for the right side.

**GPB-TR-002.** *Norms.* The spectral norm of an $n\times n$ matrix with elements below $e$ is at most $ne$. For an orthonormal set and a function $f$ in its span, $c\cdot I(\zeta,A)c=\int f^2e^{-\zeta(x-A)^2}$ lies between
zero and $\|c\|^2$, and in Fourier space $c\cdot P(\zeta)c\le\sqrt{\pi/\zeta}\,\|c\|^2$. A positive semidefinite matrix has a norm of at most its trace. Hence

<a id="gpb-eq-102"></a>
**Equation `GPB-EQ-102`**

$$
\|A-\hat A\|\le ne,\qquad \|I(\zeta,A)\|\le\min\left(1,\operatorname{tr}I\right),\qquad
\|P(\zeta)\|\le\min\left(\sqrt{\pi/\zeta},\operatorname{tr}P\right).
$$

The first entries hold for exact integrals of orthonormal functions. For stored functions multiply them by $1+\|S-1\|$. If the trace is taken from the computed matrix, add $ne$; for the norm of the computed matrix add $ne$ once more. The traces matter: they fall with $\zeta$ for a sharp factor, and stay finite for a broad one.
Without them the next bound can lose sharpness, because the sharp terms have large weights $\omega_q$. For the [pilot systems of G2](../../verification/gausslet-product.md#a-findings) this is a factor below two.

With $m^\nu_{Aq}$ and $\epsilon^\nu_{Aq}$ the two bounds for $\hat I^\nu(\zeta_q,R_{A,\nu})$, summed over all terms:

<a id="gpb-eq-103"></a>
**Equation `GPB-EQ-103`**

$$
\|V-\hat V\|\le\sum_AZ_A\sum_q\omega_q\,\mathcal D\left(m_{Aq},\epsilon_{Aq}\right),\qquad
\left\|(V-\hat V)c\right\|\le\|V-\hat V\|\,\|c\| .
$$

Single elements obey the same formula with absolute elements in place of norms. The stored weights $\omega_q$ and exponents define the sum; their rounding is the estimate `rounding` of the
[G1 design](../../design/gausslet-integrals.md#sum-evaluation) and acts like a relative error $\varepsilon_{\rm r}$ of $1/r$.

## Error of the Gaussian sum

**GPB-TR-003.** *At all distances.* Split $S(r)-1/r=e_1(r)-t(r)$ for the **stored** sum. $t\ge0$ is the sum over the omitted large nodes. By [`CGS-EQ-102`](mapped-integrals.md#cgs-eq-102) and [`CGS-EQ-103`](mapped-integrals.md#cgs-eq-103),
with $\varepsilon_+=\varepsilon_a+\varepsilon_{\rm r}$, $|e_1|\le(\varepsilon_++\varepsilon_l)/r$ for **every** $0<r\le R_{\max}$, and beyond $R_{\max}$ $|e_1|\le\varepsilon_+/r+\omega_\ast$. These hold also at short range. The restriction to $r\ge1/(\sqrt2\tau_+)$ in
[`CGS-EQ-002`](../../formulation/gausslet/mapped-integrals.md#cgs-eq-002) concerns $t$ alone, and $t$ is integrable by [`CGS-EQ-105`](mapped-integrals.md#cgs-eq-105).

For the ideal sum $\varepsilon_{\rm r}=0$, and the inequalities with $\varepsilon_+$ below are proved. $\varepsilon_{\rm r}$ is an estimate to first order, so for the stored sum they hold **if** it does. In numbers $\varepsilon_a$, $\varepsilon_l$ and $\omega_\ast$ are rounded up and $\tau_+$ down.

Let $f=\sum_{\mathbf i}c_{\mathbf i}\chi_{\mathbf i}$ and $m_A$ the integral of $f^2$ farther than $R_{\max}$ from nucleus $A$. The hydrogenic ground state gives $\frac12\|\nabla f\|^2-\lambda\int f^2/r\ge-\frac12\lambda^2\|f\|^2$ for each $\lambda>0$.
With $\lambda=\|\nabla f\|/\|f\|$ this is $\int f^2/r\le\|f\|\,\|\nabla f\|$. At a point, the Schwarz inequality gives $f^2\le\|c\|^2\prod_\nu k_\nu$ with $k_\nu(x)=\sum_i\chi^\nu_i(x)^2$. For the quadratic form of one nucleus of charge $Z_A$

<a id="gpb-eq-104"></a>
**Equation `GPB-EQ-104`**

$$
\left|\delta V_A(f)\right|\le Z_A\left[(\varepsilon_++\varepsilon_l)\int\frac{f^2}{|\mathbf r-\mathbf R_A|}\,\mathrm{d}\mathbf r+\frac{\pi}{\tau_+^2}\sup f^2+\omega_\ast m_A\right],\qquad
\int\frac{f^2}{r}\,\mathrm{d}\mathbf r\le\|f\|\,\|\nabla f\|,\quad\sup f^2\le\|c\|^2\sup_{\mathbf r}\prod_\nu k_\nu .
$$

It is a bound only if its inputs are bounds. $\|f\|^2\le(1+\delta_{\mathcal S})\|c\|^2$ with $\delta_{\mathcal S}$ from [below](#metric-energy). A sampled maximum is an estimate. For a few functions a supremum, an absolute integral or a tail can be bounded
cell by cell in $u$: in each cell every primitive and every term of $\kappa$ takes its extreme value. This is done in tests only.
The bound for the worst vector belongs to a state concentrated on one site at the nucleus and is far larger than the error of an orbital.

## One-electron energies

<a id="metric-energy"></a>
**GPB-TR-004.** *Metric.* Let $H$ and $\mathcal S=S^x\otimes S^y\otimes S^z$ be the exact matrices of the stored functions, $H$ with the kernel $S(r)$ of the **stored sum**, and $\hat H$ the computed matrix, used with the identity as metric. $\delta_{\mathcal S}=\prod(1+\delta^\nu_{\mathcal S})-1$ with $\delta^\nu_{\mathcal S}\ge\|S^\nu-1\|$ bounds $\|\mathcal S-1\|$ by
[`GPB-EQ-101`](#gpb-eq-101). In $H$ the kinetic term of $x$ carries $S^y\otimes S^z$. As $T^x\ge0$ commutes with it, the replacement by the identity changes the form by at most $\delta_{\mathcal S}\,c\cdot(T^x\otimes1\otimes1)c$. With the error $e^\nu_T$ of the elements of $\hat T^\nu$ and the right side $v$ of [`GPB-EQ-103`](#gpb-eq-103), for a unit vector $c$

<a id="gpb-eq-114"></a>
**Equation `GPB-EQ-114`**

$$
\left|c\cdot(H-\hat H)c\right|\le\beta(c)=v+(1+\delta_{\mathcal S})\sum_\nu n_\nu e^\nu_T+\delta_{\mathcal S}\,c\cdot\hat Tc .
$$

$\beta$ contains neither the Gaussian sum nor the arithmetic of a computed quotient. The latter is the inner product of $|c|$ with the right side of [`GPB-EQ-111`](#gpb-eq-111), grouping included, and is added.

*Kernel.* The alias bound holds at all distances, and the merged term and the omitted large nodes only lower $S$. So $S(r)\le(1+\varepsilon_+)/r$ for all $r$. The true energy of $S$ therefore lies above the
Coulomb energy $E_{\rm C}$ of the nuclei with the charges $(1+\varepsilon_+)Z_A$. This is the only place where the change of kernel enters. If $E_{\rm C}<0$, then $c\cdot Hc\ge E_{\rm C}\,c\cdot\mathcal Sc\ge(1+\delta_{\mathcal S})E_{\rm C}$, so for **every** unit vector $c$

<a id="gpb-eq-105"></a>
**Equation `GPB-EQ-105`**

$$
c\cdot\hat Hc\ \ge\ (1+\delta_{\mathcal S})\,E_{\rm C}\left[(1+\varepsilon_+)Z\right]-\beta(c),\qquad
E_{\rm C}\left[(1+\varepsilon_+)Z\right]=-\tfrac12(1+\varepsilon_+)^2Z^2\ \text{for one nucleus}.
$$

All terms can be evaluated at the computed vector, which need not be converged. For two nuclei $E_{\rm C}$ is [`GPB-EQ-112`](#gpb-eq-112) with the scaled charges.
In the other direction there are only estimates: the integrals and the metric change the lowest root by about $\beta(\hat c)+\delta_{\mathcal S}|\hat E|$ with the computed eigenvector $\hat c$. The kernel **raises** the energy by at most the right side of [`GPB-EQ-104`](#gpb-eq-104) for the
Coulomb ground state in the complete space; for 1s the term of the large nodes is $Z^4/\tau_+^2$.

## Interaction

**GPB-TR-005.** *Factors.* Let $w_{\rm c}$ be the computed weights, $\hat y=q/w_{\rm c}$ and $\hat y'=q'/w_{\rm c}$. The computed form is $\hat y\cdot\hat M\hat y'$. With the norms $p_q$ of the factors of term $q$ and their errors $\epsilon_q$ from [`GPB-EQ-102`](#gpb-eq-102):

<a id="gpb-eq-106"></a>
**Equation `GPB-EQ-106`**

$$
\left|\hat y\cdot(M-\hat M)\hat y'\right|\le\|\hat y\|\,\|\hat y'\|\sum_q\omega_q\,\mathcal D(p_q,\epsilon_q).
$$

*Weights.* Let $\rho_\nu<1$ be the largest quotient of the error of a weight and the **computed** weight on axis $\nu$, and $1+\varrho=\prod_\nu(1-\rho_\nu)^{-1}$. The exact $q/w$ and $\hat y$ then differ by factors within $\varrho$ of one. The unknown $|M|$ is at most $M^+$, formed from the computed
factors $P^\nu_{\rm c}(\zeta_q)$ of $\hat M$ with the errors $e^\nu_q$ of their elements. Both changes together, with the exact $\mathcal V$ for the stored sum:

<a id="gpb-eq-107"></a>
**Equation `GPB-EQ-107`**

$$
\begin{aligned}
\left|q\cdot\mathcal Vq'-\hat y\cdot\hat M\hat y'\right|&\le\left[(1+\varrho)^2-1\right]|\hat y|\cdot M^+|\hat y'|+\|\hat y\|\,\|\hat y'\|\sum_q\omega_q\,\mathcal D(p_q,\epsilon_q),\\
M^+&=\sum_q\omega_q\bigotimes_\nu\left(|P^\nu_{\rm c}(\zeta_q)|+e^\nu_q\right).
\end{aligned}
$$

The right side costs one more action and needs no dense matrix. For the error of one element $\mathbf i$ of the vector $\mathcal Vq$ take the unit charge at $\mathbf i$ as $q'$, so that $\|\hat y'\|=1/w_{{\rm c},\mathbf i}$.
For one matrix element $\mathcal V_{\mathbf i\mathbf k}$ take unit charges on both sides. The second term may then be formed with the absolute elements in place of norms, $P_{{\rm c},q}$ for the three $P^\nu_{\rm c}(\zeta_q)$: $\left\{[(1+\varrho)^2-1]M^+_{\mathbf i\mathbf k}+\sum_q\omega_q\mathcal D(|P_{{\rm c},q}|,e_q)_{\mathbf i\mathbf k}\right\}/(w_{{\rm c},\mathbf i}w_{{\rm c},\mathbf k})$.
The error of the weights is absolute with the scale of the **largest** weight of the axis, so the relative one is largest at a nucleus, where the weights are small.
A ratio $r\ge\frac12$ in [`GPB-EQ-007`](../../formulation/gausslet/product-basis.md#gpb-eq-007) limits the amplification by the division to 2 for each weight in place of the regular case.

**GPB-TR-006.** *Gaussian sum.* The replaced density $\rho'=\sum_{\mathbf i}y_{\mathbf i}\chi_{\mathbf i}$ is signed. Its square integral is at most $(1+\delta_{\mathcal S})\|y\|^2$. The Schwarz inequality after a translation, as in
[`CGS-EQ-106`](mapped-integrals.md#cgs-eq-106), bounds the part of $t$. For the part of $e_1$ split the integral of $|\rho'|/r$ at an arbitrary radius $a>0$; the inner part has $\int_{r<a}r^{-2}\,\mathrm{d}\mathbf r=4\pi a$. Let $\|\cdot\|_1$ be the integral of the absolute density and $m'$, $m''$ the parts
of $\|\rho'\|_1$, $\|\rho''\|_1$ outside a ball of radius $R_{\max}/2$ about a common point. Only pairs with one electron outside can be farther apart than $R_{\max}$:

<a id="gpb-eq-108"></a>
**Equation `GPB-EQ-108`**

$$
\begin{aligned}
\left|\delta(q\cdot\mathcal Vq')\right|\le{}&\frac{(1+\delta_{\mathcal S})\pi}{\tau_+^2}\|y\|\,\|y'\|
+(\varepsilon_++\varepsilon_l)\,\|\rho''\|_1\left(\frac{\|\rho'\|_1}{a}+\sqrt{4\pi a(1+\delta_{\mathcal S})}\,\|y\|\right)\\
&+\omega_\ast\left(\|\rho'\|_1m''+m'\|\rho''\|_1\right)\qquad(a>0),
\end{aligned}
$$

with $\rho''$ the density of $q'$. The library does not provide the absolute integrals, and this bound is used only in tests of single elements, with the bounds cell by cell of [above](#gpb-eq-104).
For the density of orbitals the effect is **estimated**: the energy is evaluated again with a finer sum and a larger $R_{\max}$.

<a id="both-minima"></a>
**GPB-TR-007.** *Relaxation.* Let $F_{\rm d}$ and $F$ be the closed-shell energies of a set of orthonormal orbitals in the same basis, with and without the diagonal rule. By [`GPB-EQ-009`](../../formulation/gausslet/product-basis.md#gpb-eq-009) $F_{\rm d}(C)-F(C)=\Delta E_{\rm d}(C)$.
Let $C_{\rm d}$ be a set whose $F_{\rm d}$ lies at most $\eta_{\rm d}\ge0$ above the **global** minimum of $F_{\rm d}$, and $C_{\rm f}$ one whose $F$ lies at most $\eta\ge0$ above that of $F$. Each set is a trial for the other functional, so

<a id="gpb-eq-109"></a>
**Equation `GPB-EQ-109`**

$$
\Delta E_{\rm d}(C_{\rm d})-\eta_{\rm d}\ \le\ \min F_{\rm d}-\min F\ \le\ \Delta E_{\rm d}(C_{\rm f})+\eta .
$$

This is a statement on the total energy, not on its exchange part. A converged calculation gives neither $\eta_{\rm d}$ nor $\eta$: a small residual does not exclude a lower minimum elsewhere. In practice the ends are therefore **estimates**, under the assumption that both
solutions are the global minima. For exact minimizers the width is the sum of the two relaxation energies, $F_{\rm d}(C_{\rm f})-F_{\rm d}(C_{\rm d})$ and $F(C_{\rm d})-F(C_{\rm f})$. It is of second order in the change of the
occupied space if that change is small and both minima are smooth and isolated. One calculation with the diagonal rule gives only the lower end.

<a id="pair-densities"></a>
## Complete integrals without a four-index array

**GPB-TR-008.** Insert the stored line [`GIN-EQ-107`](mapped-integrals.md#gin-eq-107), with stride $L_s$, primitive width $\rho_s$ and amplitudes $c^s_m$, on each axis. An orbital is then $f=\prod_\nu\sqrt{\kappa_\nu}$ times
$\sum_{\mathbf m}F_{\mathbf m}\prod_\nu g(L_su_\nu-m_\nu)$ with $F_{\mathbf m}=\mathcal A^3\sum_{\mathbf i}c_{\mathbf i}\prod_\nu c^s_{m_\nu-L_s(j^\nu_0+i_\nu)}$. In a product of two orbitals the densities $\kappa_\nu$ cancel the Jacobian. Two equal Gaussians multiply to one Gaussian at the midpoint:
$(y-m)^2+(y-m')^2=2(y-\frac{m+m'}{2})^2+\frac12(m-m')^2$. With $\hat g_a(u)=e^{-(L_su-a/2)^2/\rho_s^2}$ and integer triples $\mathbf a$

<a id="gpb-eq-110"></a>
**Equation `GPB-EQ-110`**

$$
f f'\,\mathrm{d}\mathbf r=\sum_{\mathbf a}D_{\mathbf a}\prod_\nu\hat g_{a_\nu}(u_\nu)\,\mathrm{d}u_\nu,\qquad
D_{\mathbf a}=\sum_{\mathbf m+\mathbf m'=\mathbf a}F_{\mathbf m}F'_{\mathbf m'}\,e^{-|\mathbf m-\mathbf m'|^2/(4\rho_s^2)} .
$$

There are $2L_s$ functions for each site, 6 with one stage, plus those of the tails. Inserting this in the double integral with a Gaussian of the sum gives
[`GPB-EQ-010`](../../formulation/gausslet/product-basis.md#gpb-eq-010). It is an identity. The Coulomb part of [`GPB-EQ-009`](../../formulation/gausslet/product-basis.md#gpb-eq-009) needs one evaluation with $\sum_aD^{aa}$, the exchange part one for each pair of orbitals.

<a id="amplitude-cut"></a>
**GPB-TR-011.** *Cuts.* Keep only amplitudes with $|m|\le m_{\rm c}$ and write $\tilde f$ for the orbital from them. Because the Jacobian cancels and $\mathcal A^2\sqrt\pi\rho_s/L_s=1$, overlaps on one axis have a closed form. Let
$S^\nu$, $\tilde S^\nu$ and $E^\nu$ be the sums $\sum c^s_mc^s_{m'}\,e^{-(L_si+m-L_sj-m')^2/(4\rho_s^2)}$ over all, over the kept and over the omitted $m,m'$. Replace the amplitudes on one axis after the other, as in GPB-TR-001: the axes before the changed one are then cut,
those after it complete. The norms of the three steps add up to $t_a$. With $\|\tilde f_a\|\le\|f_a\|+t_a$ the absolute integral of the discarded density $f_af_b-\tilde f_a\tilde f_b$ is at most $\Lambda_{ab}$, and by the Schwarz inequality and [`GPB-EQ-104`](#gpb-eq-104) the
potential of $|f_af_b|$ is at most $\Phi_{ab}$ at every point. Write the change of the integral as
$(\rho_-|\sigma)+(\rho|\sigma_-)-(\rho_-|\sigma_-)$ with the complete densities $\rho,\sigma$ and their discarded parts $\rho_-,\sigma_-$. In the last term only $S(r)\le S(0)$, the sum of the stored weights, is used. So for cuts of **any** size

<a id="gpb-eq-113"></a>
**Equation `GPB-EQ-113`**

$$
\begin{aligned}
\|f_a-\tilde f_a\|&\le t_a=\sum_\nu\Bigl[c_a\cdot\Bigl(\bigotimes_{\nu'<\nu}\tilde S^{\nu'}\otimes E^\nu\otimes\bigotimes_{\nu'>\nu}S^{\nu'}\Bigr)c_a\Bigr]^{1/2},\\
\Lambda_{ab}&=t_a\|f_b\|+\|f_a\|t_b+t_at_b+\Lambda'_{ab},\qquad
\Phi_{ab}=(1+\varepsilon_+)\sqrt{\|f_a\|\,\|\nabla f_a\|\,\|f_b\|\,\|\nabla f_b\|},\\
\left|\delta(ab|cd)\right|&\le\Lambda_{ab}\Phi_{cd}+\Lambda_{cd}\Phi_{ab}+S(0)\,\Lambda_{ab}\Lambda_{cd}.
\end{aligned}
$$

$\Lambda'_{ab}$ belongs to pairs of kept amplitudes that are left out as well, for example with $|m_\nu-m'_\nu|>d_{\rm c}$. It is $(\sqrt\pi\rho_s/L_s)^3\|\tilde F_a\|\,\|\tilde F_b\|$ times the sum of the omitted factors
$e^{-|\mathbf d|^2/(4\rho_s^2)}$ over integer triples $\mathbf d$. The norms are those of the complete orbitals: $\|f_a\|^2\le(1+\delta_{\mathcal S})\|c_a\|^2$ and, by [`GPB-EQ-114`](#gpb-eq-114),
$\|\nabla f_a\|^2\le2(1+\delta_{\mathcal S})\left(c_a\cdot\hat Tc_a+\|c_a\|^2\sum_\nu n_\nu e^\nu_T\right)$. For a sum of densities add their $\Lambda$ and their $\Phi$. $E^\nu$ is formed from the omitted amplitudes and never as a difference.

The charge, $(\sqrt\pi\rho_s/L_s)^3\sum_{\mathbf a}D_{\mathbf a}=c\cdot\mathcal Sc'$, is a check against blunders only. A signed loss of charge may vanish while the energy changes in first order, so it gives **no** uncertainty.

## Rounding of an action

**GPB-TR-009.** *One contraction.* Let $y=\sum_q\omega_q(A_q\otimes B_q\otimes C_q)c$ with $K$ terms and **given** arrays be formed by [`GPB-EQ-005`](../../formulation/gausslet/product-basis.md#gpb-eq-005), where the last stage adds to the result. A back end may add each product of the last stage to the result on its own.
A product then passes at most $n_x+n_y$ roundings in the first two stages, two multiplications in the last one, and $Kn_z$ additions. Let $\nu_{\rm a}=n_x+n_y+Kn_z+2$ and $y^+=\sum_q|\omega_q|(|A_q|\otimes|B_q|\otimes|C_q|)|c|$. The same count holds for the computed $\operatorname{fl}(y^+)$, which is therefore too small by at most the factor $(1-2\nu_{\rm a}\epsilon)/(1-\nu_{\rm a}\epsilon)$. For each element

<a id="gpb-eq-111"></a>
**Equation `GPB-EQ-111`**

$$
\left|\operatorname{fl}(y)-y\right|\le\frac{\nu_{\rm a}\epsilon}{1-\nu_{\rm a}\epsilon}\,y^+\le\frac{\nu_{\rm a}\epsilon}{1-2\nu_{\rm a}\epsilon}\operatorname{fl}(y^+)\qquad\left(\nu_{\rm a}\epsilon<\tfrac12\right).
$$

It holds for any order of the additions and with fused operations, for conventional products of matrices only, and without overflow or underflow.
The actual actions have more roundings. The [design](../../design/gausslet-product.md#rounding) counts them, checks the condition, refuses products of weights outside the normal range and adds an allowance for underflow elsewhere. The errors of the arrays themselves are not contained.

## Reference for two centers

**GPB-TR-010.** One electron moves in the field of $Z_1$ and $Z_2$ at the distance $R$. With $r_1=\frac R2(\xi+\eta)$ and $r_2=\frac R2(\xi-\eta)$, $\xi\ge1$ and $|\eta|\le1$, the Laplacian of a function without dependence on the azimuth is
$\frac{4}{R^2(\xi^2-\eta^2)}$ times $\partial_\xi(\xi^2-1)\partial_\xi+\partial_\eta(1-\eta^2)\partial_\eta$. Multiply the Schrödinger equation for the electronic energy $e=-2p^2/R^2$ by $-\frac{R^2}2(\xi^2-\eta^2)$ and insert $X(\xi)Y(\eta)$. It separates with one constant $A$:

<a id="gpb-eq-112"></a>
**Equation `GPB-EQ-112`**

$$
\begin{aligned}
\frac{\mathrm{d}}{\mathrm{d}\xi}\left[(\xi^2-1)X'\right]+\left[R(Z_1+Z_2)\xi-p^2\xi^2+A\right]X&=0,\\
\frac{\mathrm{d}}{\mathrm{d}\eta}\left[(1-\eta^2)Y'\right]+\left[R(Z_2-Z_1)\eta+p^2\eta^2-A\right]Y&=0 .
\end{aligned}
$$

For the ground state neither function has a node, so $A$ is the largest eigenvalue of the second equation and $-A$ the largest of the first. The common $A$ fixes $p$. Legendre polynomials for $Y$ and $e^{-t/2}$ times Laguerre polynomials
in $t=2p(\xi-1)$ for $X$ give small matrices with closed elements. This uses no gausslet, no Gaussian sum and no grid.
