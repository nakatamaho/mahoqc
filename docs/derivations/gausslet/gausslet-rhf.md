# Closed-shell Hartree–Fock in the product basis of gausslets: derivations

G3, 2026-12-28, accepted by the owner the same day ([owner decisions](../../notes/gausslet/g3-gausslet-rhf-notes.md#owner-decisions)). See the
[notes](../../notes/gausslet/g3-gausslet-rhf-notes.md),
[notation](../../formulation/notation.md#gausslet-rhf-notation),
[normative results](../../formulation/gausslet/gausslet-rhf.md),
[design](../../design/gausslet-rhf.md) and
[verification plan](../../verification/gausslet-rhf.md).
All derivations are MahoQC's own, from the results of G1 and G2, the [Hartree–Fock equations of M3](../../formulation/scf/hartree-fock.md) and elementary analysis. Exact steps are checked by the
[symbolic program](../../../tools/symbolic/verify_gausslet_rhf.py).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`GRH-EQ-101`](#grh-eq-101) | Fluctuation of the site charges of a determinant | [`GRH-EQ-003`](../../formulation/gausslet/gausslet-rhf.md#grh-eq-003) |
| [`GRH-EQ-102`](#grh-eq-102) | Energy to second order around orthonormal orbitals | [`GRH-EQ-005`](../../formulation/gausslet/gausslet-rhf.md#grh-eq-005) |
| [`GRH-EQ-103`](#grh-eq-103) | Quarter of the matrix of the second derivatives | [`GRH-EQ-009`](../../formulation/gausslet/gausslet-rhf.md#grh-eq-009) |
| [`GRH-EQ-104`](#grh-eq-104) | Energy error from the residual | [`GRH-EQ-009`](../../formulation/gausslet/gausslet-rhf.md#grh-eq-009) |
| [`GRH-EQ-105`](#grh-eq-105) | Sums of squares, and a floor of the energy | [`GRH-EQ-105`](#grh-eq-105) |
| [`GRH-EQ-106`](#grh-eq-106) | Normalization with the metric defect | [`GRH-EQ-106`](#grh-eq-106) |
| [`GRH-EQ-107`](#grh-eq-107) | Error of the energy from the factors | [`GRH-EQ-107`](#grh-eq-107) |
| [`GRH-EQ-108`](#grh-eq-108) | Relaxation without a second self-consistent calculation | [`GRH-EQ-011`](../../formulation/gausslet/gausslet-rhf.md#grh-eq-011) |
| [`GRH-EQ-109`](#grh-eq-109) | Complete integrals with one open function | [`GRH-EQ-109`](#grh-eq-109) |
| [`GRH-EQ-110`](#grh-eq-110) | Virial relation | [`GRH-EQ-110`](#grh-eq-110) |
| [`GRH-EQ-111`](#grh-eq-111) | Reference for atoms with s orbitals | [`GRH-EQ-111`](#grh-eq-111) |
| [`GRH-EQ-112`](#grh-eq-112) | Reference for two nuclei: one-electron forms | [`GRH-EQ-112`](#grh-eq-112) |
| [`GRH-EQ-113`](#grh-eq-113) | Reference for two nuclei: potential and repulsion | [`GRH-EQ-113`](#grh-eq-113) |
| [`GRH-EQ-114`](#grh-eq-114) | Second route: repulsion from a weak Poisson equation on a finite domain | [`GRH-EQ-114`](#grh-eq-114) |
| [`GRH-EQ-115`](#grh-eq-115) | Residual and commutator in the trial space | [`GRH-EQ-115`](#grh-eq-115) |

## Energy of a determinant

**GRH-TR-001.** *Site charges.* Moving $\hat a_{\mathbf i\sigma}$ next to its adjoint gives
$\hat a^\dagger_{\mathbf i\sigma}\hat a^\dagger_{\mathbf k\sigma'}\hat a_{\mathbf k\sigma'}\hat a_{\mathbf i\sigma}=\hat n_{\mathbf i\sigma}\hat n_{\mathbf k\sigma'}-\delta_{\mathbf i\mathbf k}\delta_{\sigma\sigma'}\hat n_{\mathbf i\sigma}$, the first line of
[`GRH-EQ-003`](../../formulation/gausslet/gausslet-rhf.md#grh-eq-003). For a determinant the expectation value of the left side is $D^\sigma_{\mathbf i\mathbf i}D^{\sigma'}_{\mathbf k\mathbf k}-\delta_{\sigma\sigma'}(D^\sigma_{\mathbf i\mathbf k})^2$. So

<a id="grh-eq-101"></a>
**Equation `GRH-EQ-101`**

$$
\langle\hat n_{\mathbf i}\hat n_{\mathbf k}\rangle=n_{\mathbf i}n_{\mathbf k}+\sum_\sigma\left[\delta_{\mathbf i\mathbf k}D^\sigma_{\mathbf i\mathbf i}-(D^\sigma_{\mathbf i\mathbf k})^2\right].
$$

Multiplied by $\frac12\mathcal V_{\mathbf i\mathbf k}$ and summed, the term with $\delta_{\mathbf i\mathbf k}$ is $\frac12\sum_{\mathbf i}\mathcal V_{\mathbf i\mathbf i}n_{\mathbf i}$ and cancels the one-body term. With $D^\alpha=D^\beta=CC^{\mathsf T}$ the rest is the two-electron part of
[`GRH-EQ-002`](../../formulation/gausslet/gausslet-rhf.md#grh-eq-002). For one electron the two remaining terms cancel as well, since $D_{\mathbf i\mathbf k}=c_{\mathbf i}c_{\mathbf k}$: this is the energy form of [`GRH-EQ-010`](../../formulation/gausslet/gausslet-rhf.md#grh-eq-010).

**GRH-TR-002.** *Second order.* Let $C$ be orthonormal and $\Delta=(d_1,\dots,d_{n_o})$ orthogonal to all $c_b$. Every orthonormal set near $C$ is, up to a rotation among the occupied orbitals, $C'=(C+\Delta)(1+\Delta^{\mathsf T}\Delta)^{-1/2}$. The density matrix of one spin changes by
$D_1=C\Delta^{\mathsf T}+\Delta C^{\mathsf T}$ in first order and by $D_2=\Delta\Delta^{\mathsf T}-C\Delta^{\mathsf T}\Delta C^{\mathsf T}$ in second. $F_{\rm d}$ is linear plus quadratic in this matrix, with the derivative $2F_C$. Its quadratic part at $D_1$ is $2\operatorname{diag}(D_1)\cdot\mathcal V\operatorname{diag}(D_1)-\sum_{\mathbf i\mathbf k}\mathcal V_{\mathbf i\mathbf k}(D_1)_{\mathbf i\mathbf k}^2$. Together

<a id="grh-eq-102"></a>
**Equation `GRH-EQ-102`**

$$
F_{\rm d}(C')=F_{\rm d}(C)+4\sum_ad_a\cdot r_a+2\sum_ad_a\cdot(\mathcal H\Delta)_a+O(\|\Delta\|^3),
$$

where, with the projector $\Pi=1-CC^{\mathsf T}$ and $s=\sum_bc_b\circ d_b$,

<a id="grh-eq-103"></a>
**Equation `GRH-EQ-103`**

$$
(\mathcal H\Delta)_a=\Pi\Bigl[F_Cd_a-\sum_bd_b\epsilon_{ba}+4c_a\circ\mathcal Vs-\sum_bd_b\circ\mathcal V(c_a\circ c_b)-\sum_bc_b\circ\mathcal V(c_a\circ d_b)\Bigr].
$$

$\mathcal H\Delta$ is the projected change of the residual. $\mathcal H$ is a **quarter** of the matrix of the second derivatives and symmetric on the $n_o(N-n_o)$ parameters. One action costs $n_o$ applications of $h$ and $2n_o^2+1$ of $\mathcal V$, if the potentials of the occupied pairs are kept. Up to rotations among the occupied orbitals, $C$ is a strict local minimum if $\mathcal R=0$ and the smallest eigenvalue $\lambda_1$ of $\mathcal H$ is positive.

*Residual in the trial space.* Let $F$ be the Fock matrix of the small problem, $D=2YY^{\mathsf T}$ and $\rho_a=Fy_a-\sum_by_b\epsilon_{ba}$. Then $FD-DF=2\sum_a(\rho_ay_a^{\mathsf T}-y_a\rho_a^{\mathsf T})$. As $\rho_a$ is orthogonal to all $y_b$, the square sum of its elements is $8\sum_a\|\rho_a\|^2$. `scf` tests the **largest** element $e_{\max}$ of the $m\times m$ matrix, so

<a id="grh-eq-115"></a>
**Equation `GRH-EQ-115`**

$$
\Bigl(\sum_a\|\rho_a\|^2\Bigr)^{1/2}=\frac{\|FD-DF\|_{\rm F}}{\sqrt8}\le\frac m{\sqrt8}\,e_{\max}.
$$

The left side is the part of the full residual inside the space. New directions do not remove it, only a new solution of the small problem does. The relation is exact for one Fock matrix; the residual formed afresh differs by rounding.

**GRH-TR-003.** *Energy error.* Suppose $\mathcal H$ is positive. The quadratic model has its minimum at $\Delta=-\mathcal H^{-1}\mathcal R$ with the collection $\mathcal R$ of [`GRH-EQ-005`](../../formulation/gausslet/gausslet-rhf.md#grh-eq-005):

<a id="grh-eq-104"></a>
**Equation `GRH-EQ-104`**

$$
F_{\rm d}(C)-F_{\rm d}^{\rm min}\approx2\sum_ar_a\cdot(\mathcal H^{-1}\mathcal R)_a\le\frac2{\lambda_1}\|\mathcal R\|^2 .
$$

The energy error is of second order in the residual. The right side is pessimistic: late residuals lie at high kinetic energy, where $\mathcal H\approx T-\epsilon_{aa}$ is much larger than $\lambda_1$. This is why
$\eta_{\rm c}$ of [`GRH-EQ-009`](../../formulation/gausslet/gausslet-rhf.md#grh-eq-009) uses $(T+\tau_a)^{-1}$ in place of $\mathcal H^{-1}$. It is not a bound, since the attraction lowers $\mathcal H$.

## A floor of the energy with the diagonal rule

<a id="grh-as-001"></a>
**GRH-AS-001.** $\mathcal V_{\mathbf i\mathbf k}\ge0$ for all pairs of sites. The kernel is positive, but the gausslets are not, so this is no theorem. All pairs can be tested for small sets only. Some rows of $\mathcal V$, each of which is one action on a unit charge, are a screen and verify nothing for the other rows.

**GRH-TR-004.** The symmetric double sum is a sum of squares, for any two vectors:

<a id="grh-eq-105"></a>
**Equation `GRH-EQ-105`**

$$
\begin{aligned}
q^{aa}\cdot\mathcal Vq^{bb}-q^{ab}\cdot\mathcal Vq^{ab}&=\tfrac12\sum_{\mathbf i\mathbf k}\mathcal V_{\mathbf i\mathbf k}\left(c_{\mathbf ia}c_{\mathbf kb}-c_{\mathbf ib}c_{\mathbf ka}\right)^2,\\
F_{\rm d}(C)&\ge E_{\rm nuc}+2\sum_{a=1}^{n_o}e_a[h]\qquad\text{under GRH-AS-001},
\end{aligned}
$$

with the lowest eigenvalues $e_a[h]$. The two-electron part of [`GRH-EQ-002`](../../formulation/gausslet/gausslet-rhf.md#grh-eq-002) is the sum of the first line over $a,b$ plus $\sum_{ab}q^{aa}\cdot\mathcal Vq^{bb}\ge0$. So a determinant cannot fall below the energy of independent electrons. This excludes a collapse without limit and no more: $\mathcal V=0$ satisfies the assumption and loses the whole repulsion.
For one occupied spin orbital the first line says $x\cdot(J-K)x\ge0$, and with $(J-K)c=0$ the lowest eigenvector of $h$ is also a lowest one of $h+J-K$: filling the lowest level is consistent.

## Metric

**GRH-TR-005.** The energy of a set of coefficients means that of the orthonormal functions made from them. Let $\mathcal S$ be the overlap matrix of the stored functions, $\|\mathcal S-1\|\le\delta_{\mathcal S}$. Orbitals with $C^{\mathsf T}C=1$ have the overlaps $1+\Delta_C$, $\|\Delta_C\|\le\delta_{\mathcal S}$. The functions with the coefficients $C(1+\Delta_C)^{-1/2}$ are orthonormal. Their change is
$-\frac12C\Delta_C$ in first order, lies in the occupied space, and changes the energy formula by $4\sum_a(-\frac12)\sum_b\epsilon_{ab}(\Delta_C)_{ba}$:

<a id="grh-eq-106"></a>
**Equation `GRH-EQ-106`**

$$
\left|\delta F_{\mathcal S}\right|=2\left|\operatorname{tr}\epsilon\Delta_C\right|+O(\delta_{\mathcal S}^2)\le2\delta_{\mathcal S}\sum_a|\epsilon_a|+O(\delta_{\mathcal S}^2),
$$

with the eigenvalues $\epsilon_a$ of $\epsilon$. It is an estimate, because the second order is left out and $\epsilon$ is that of the computed orbitals. It covers the normalization only. For computed orbitals replace $\delta_{\mathcal S}$ by $\delta_{\mathcal S}+\|C^{\mathsf T}C-1\|$.
*Kinetic form.* That of the axis $x$ is $T^x\otimes S^y\otimes S^z$, but the program has the identity in place of $S^y\otimes S^z$. For two electrons in each orbital the last term of [`GPB-EQ-114`](product-basis.md#gpb-eq-114) gives at most $2\delta_{\mathcal S}\sum_ac_a\cdot\hat Tc_a$, which is part of $\beta$ below. Better integrals do not remove it.

## Errors of the factors

**GRH-TR-006.** Let $\hat F_{\rm d}$ be the functional with the computed arrays. For fixed $C$ with $C^{\mathsf T}C=1$ the errors of the parts add up. $\beta(c)$ is [`GPB-EQ-114`](product-basis.md#gpb-eq-114), $b(q,q')$ the right side of [`GPB-EQ-107`](product-basis.md#gpb-eq-107), and $\rho=\sum_aq^{aa}$:

<a id="grh-eq-107"></a>
**Equation `GRH-EQ-107`**

$$
\left|F_{\rm d}(C)-\hat F_{\rm d}(C)\right|\le u_E(C)=2\sum_a\beta(c_a)+2b(\rho,\rho)+\sum_{a,b}b(q^{ab},q^{ab})+|\delta F_{\mathcal S}|,\qquad
\left|\min F_{\rm d}-\min\hat F_{\rm d}\right|\le\max\{u_E(C_\ast),u_E(\hat C)\}.
$$

$C_\ast$ and $\hat C$ are the global minimizers, each a trial for the other functional, as in [GPB-TR-007](product-basis.md#both-minima). These would be bounds if the errors of the factors were bounds and if $|\delta F_{\mathcal S}|$ had no second order. The errors are estimates ([`GPB-AS-001`](product-basis.md#gpb-as-001)), and only $u_E(\hat C)$ is known, for a stationary point that need not be the global minimizer. So $u_E$ is an **estimate**, for one calculation, and no measurement of a refinement.
Not contained: the [rounding](../../design/gausslet-rhf.md#rounding); the convergence, [`GRH-EQ-104`](#grh-eq-104); the Gaussian sum, the box and the diagonal rule, which are properties of the model.

## Relaxation

**GRH-TR-007.** Subtract $\min F$ from $F_{\rm d}(C)=F(C)+\Delta E_{\rm d}(C)$ for the computed orbitals $C$, converged or not. They are a trial for $F$, so the rest $\varrho$ is not negative. With the two-electron parts $G$ and $G_{\rm d}$ of the two Fock operators and the residual $\mathcal R$ of $F_{\rm d}$, the residual of $F$ at $C$ is $r_a+\delta_a$, $\delta_a=\Pi(G-G_{\rm d})c_a$, because $h$ is common: $\delta_a$ is the complete minus the diagonal residual, while $\Delta E_{\rm d}$ is the diagonal minus the complete energy. Write $\delta=(\delta_1,\dots,\delta_{n_o})$. [`GRH-EQ-104`](#grh-eq-104) for $F$ gives

<a id="grh-eq-108"></a>
**Equation `GRH-EQ-108`**

$$
F_{\rm d}(C)-\min F=\Delta E_{\rm d}(C)+\varrho,\qquad
0\le\varrho=F(C)-\min F\approx2\,(\mathcal R+\delta)\cdot\mathcal H^{-1}(\mathcal R+\delta)\le\varrho_+=\frac2{\lambda}\left(\|\mathcal R\|+\|\delta\|\right)^2 ,
$$

$\|\delta\|^2=\sum_a\|\delta_a\|^2$. The first equation and $\varrho\ge0$ hold for **every** orthonormal $C$. So the lower end of [`GPB-EQ-109`](product-basis.md#gpb-eq-109) is corrected by $\varrho$; this is not the width of that interval, which has a second relaxation energy in it.
The rest is an **estimate** under three assumptions: $C$ lies next to the global minimum of $F$; the second order is enough; and $\lambda$ is not above the smallest eigenvalue of $\mathcal H$ of $F$. Only $\mathcal H$ of $F_{\rm d}$ is at hand, from an iteration that approaches $\lambda_1$ from above. That the two operators have nearly the same vectors $\delta$ on the occupied orbitals does not prove that their second derivatives are close. Therefore $\lambda=\frac12\lambda_1$ is used, a choice and no bound, and on small sets $\varrho_+$ is compared with the true $\varrho$.

**GRH-TR-008.** *Open function.* $\delta_a$ needs the complete integrals with one function $\chi_{\mathbf i}$ left open. Insert $\chi_{\mathbf i}$ for one orbital in [`GPB-EQ-110`](product-basis.md#gpb-eq-110). With the amplitudes $A_{\mathbf m\mathbf i}=\mathcal A^3\prod_\nu c^s_{m_\nu-L_s(j^\nu_0+i_\nu)}$ of the function and $F^b_{\mathbf m'}$ of the orbital

<a id="grh-eq-109"></a>
**Equation `GRH-EQ-109`**

$$
\begin{aligned}
(\chi_{\mathbf i}f_b|cd)&=\sum_{\mathbf m}A_{\mathbf m\mathbf i}\sum_{\mathbf m'}F^b_{\mathbf m'}\,e^{-|\mathbf m-\mathbf m'|^2/(4\rho_s^2)}\,\Phi^{cd}_{\mathbf m+\mathbf m'},\\
\Phi^{cd}&=\sum_q\omega_q\left[\hat P^x(\zeta_q)\otimes\hat P^y(\zeta_q)\otimes\hat P^z(\zeta_q)\right]D^{cd},\qquad \sum_{\mathbf i}c_{\mathbf ia}(\chi_{\mathbf i}f_b|cd)=(ab|cd).
\end{aligned}
$$

$(Gc_a)_{\mathbf i}=\sum_b\left[2(\chi_{\mathbf i}f_a|bb)-(\chi_{\mathbf i}f_b|ab)\right]$. This is the transpose of the steps that form $D$, with the same cuts. The last relation tests it against [`GPB-EQ-010`](../../formulation/gausslet/product-basis.md#gpb-eq-010), but it sees only the part along the occupied orbitals, while $\delta_a$ is the part orthogonal to them. The elements themselves must be compared as well.

## Virial relation

**GRH-TR-009.** Scale the exact orbitals of a complete space by $f(\mathbf r)\to s^{3/2}f(s\mathbf r)$ at fixed nuclei, which is the same as fixed orbitals and all distances of the nuclei times $s$: $E(s;R)=s^2T+sV(sR)$. Stationarity at $s=1$ gives, with the total potential energy $V_{\rm tot}$ including $E_{\rm nuc}$ and $T$ the kinetic energy,

<a id="grh-eq-110"></a>
**Equation `GRH-EQ-110`**

$$
2T+V_{\rm tot}=-R\frac{\mathrm{d}E}{\mathrm{d}R}\qquad(\text{two nuclei}),\qquad -V_{\rm tot}/T=2\quad(\text{one nucleus}).
$$

A finite basis is not closed under scaling, and its deviation is of first order in the error of the orbitals, while the energy error is of second. The relation is a diagnostic only. For one nucleus the best scaling $s=-V_{\rm tot}/(2T)$ lowers the energy of any orbitals by $\frac T4(2+V_{\rm tot}/T)^2$, so their energy error is at least this large. For two nuclei $T$ is compared with that of the reference.

## Independent references

The share of basis and box needs Hartree–Fock energies that contain no gausslet, no Gaussian and no Gaussian sum. For the four systems all occupied orbitals are taken as symmetric about the center or the axis; two coordinates are then enough. Two routes are derived, with different potentials, functions and domains. They share this symmetry, the Hartree–Fock equations, and for two nuclei the coordinates.

**GRH-TR-010.** *Atoms.* For $f_a=u_a(r)/(\sqrt{4\pi}r)$ let $Q_{ab}(r)=\int_0^ru_au_b\,\mathrm{d}r'$ be the charge inside $r$. The field of a spherical charge is $Q/r^2$, and its potential $\Phi_{ab}(r)$ is the integral from infinity; it belongs to the signed product $f_af_b$ and is not the bound $\Phi_{ab}$ of [`GPB-EQ-113`](product-basis.md#gpb-eq-113). Integration by parts gives

<a id="grh-eq-111"></a>
**Equation `GRH-EQ-111`**

$$
f_a\cdot hf_b=\int_0^\infty\left(\tfrac12u_a'u_b'-\frac Zru_au_b\right)\mathrm{d}r,\qquad
\Phi_{ab}(r)=\int_r^\infty\frac{Q_{ab}(t)}{t^2}\,\mathrm{d}t,\qquad
(ab|cd)=\int_0^\infty\frac{Q_{ab}(r)Q_{cd}(r)}{r^2}\,\mathrm{d}r .
$$

**GRH-TR-011.** *Two nuclei.* Take the coordinates of [`GPB-EQ-112`](product-basis.md#gpb-eq-112). The volume element is $\frac{R^3}8(\xi^2-\eta^2)$ and the squared scale factors give for functions without dependence on the azimuth, integrated over $\xi\ge1$, $|\eta|\le1$,

<a id="grh-eq-112"></a>
**Equation `GRH-EQ-112`**

$$
\begin{aligned}
\int fg\,\mathrm{d}\mathbf r&=\frac{\pi R^3}4\iint(\xi^2-\eta^2)fg\,\mathrm{d}\xi\mathrm{d}\eta,\\
\tfrac12\int\nabla f\cdot\nabla g\,\mathrm{d}\mathbf r&=\frac{\pi R}2\iint\left[(\xi^2-1)\partial_\xi f\,\partial_\xi g+(1-\eta^2)\partial_\eta f\,\partial_\eta g\right]\mathrm{d}\xi\mathrm{d}\eta,\\
\int\left(\frac{Z_1}{r_1}+\frac{Z_2}{r_2}\right)fg\,\mathrm{d}\mathbf r&=\frac{\pi R^2}2\iint\left[Z_1(\xi-\eta)+Z_2(\xi+\eta)\right]fg\,\mathrm{d}\xi\mathrm{d}\eta .
\end{aligned}
$$

The potential $\Phi$ of a density $\rho$ obeys $\nabla^2\Phi=-4\pi\rho$, that is $\partial_\xi(\xi^2-1)\partial_\xi\Phi+\partial_\eta(1-\eta^2)\partial_\eta\Phi=-\pi R^2(\xi^2-\eta^2)\rho$. With Legendre polynomials, $\Phi=\sum_l\Phi_l(\xi)P_l(\eta)$ and $\sigma_l(\xi)=\int(\xi^2-\eta^2)\rho P_l(\eta)\,\mathrm{d}\eta$, each $l$ separates.
The substitution $\Phi_l=P_l(\xi)g_l$ removes the term with $l(l+1)$, because $P_l(\xi)$ solves the homogeneous equation: $[(\xi^2-1)P_l^2g_l']'=-\frac{2l+1}2\pi R^2P_l\sigma_l$. Regularity at $\xi=1$ and decay at infinity fix both constants:

<a id="grh-eq-113"></a>
**Equation `GRH-EQ-113`**

$$
\begin{aligned}
Q_l(\xi)&=\int_1^\xi P_l(t)\sigma_l(t)\,\mathrm{d}t,\qquad
\Phi_l(\xi)=\frac{2l+1}2\pi R^2P_l(\xi)\int_\xi^\infty\frac{Q_l(t)\,\mathrm{d}t}{(t^2-1)P_l(t)^2},\\
(\rho|\rho')&=\frac{\pi^2R^5}8\sum_{l\ge0}(2l+1)\int_1^\infty\frac{Q_l(\xi)Q'_l(\xi)}{(\xi^2-1)P_l(\xi)^2}\,\mathrm{d}\xi .
\end{aligned}
$$

$Q'_l$ belongs to $\rho'$. The last line follows from the first by parts and is a sum of squares for $\rho=\rho'$. The integral to infinity must be formed **from the outside inward**, since it is multiplied by the growing $P_l$. If the density is cut at the last node, $Q_l$ is constant beyond it, and this part of the integral must be kept for **every** $l$. For $l=1$ it is of order $\xi^{-3}$ and its contribution to $\Phi_1$ of order $\xi^{-2}$; dropped beyond $\xi=23$ it still changes the energy of LiH by 0.08 mEh.

**GRH-TR-012.** *Second route.* The potential of $\rho$ satisfies $\int\nabla v\cdot\nabla\Phi\,\mathrm{d}\mathbf r=4\pi\int v\rho\,\mathrm{d}\mathbf r$ for every $v$ that vanishes at infinity. Let $\Phi$ be sought among functions $v_1,v_2,\dots$ With $x=1/\xi$ all integrals are over $0<x\le1$, $|\eta|\le1$, and with [`GRH-EQ-112`](#grh-eq-112)

<a id="grh-eq-114"></a>
**Equation `GRH-EQ-114`**

$$
\begin{aligned}
A_{pq}&=\int\nabla v_p\cdot\nabla v_q\,\mathrm{d}\mathbf r=\pi R\iint\left[(1-x^2)\partial_xv_p\,\partial_xv_q+\frac{1-\eta^2}{x^2}\partial_\eta v_p\,\partial_\eta v_q\right]\mathrm{d}x\mathrm{d}\eta,\\
b_p&=\int v_p\rho\,\mathrm{d}\mathbf r,\qquad
(\rho|\rho')\approx4\pi\,b\cdot A^{-1}b',\qquad 4\pi\,b\cdot A^{-1}b\le(\rho|\rho).
\end{aligned}
$$

For independent $v_p$ and exact integrals the solution is the projection of $\Phi$ in the norm $\int|\nabla\Phi|^2=4\pi(\rho|\rho)$, hence the inequality. Functions $x\,p_j(2x-1)P_l(\eta)$ with polynomials $p_j$ have the decay of a potential, $x^2p_j(2x-1)P_l(\eta)$ serve for the orbitals. This route has no charge inside a surface, no inner or outer integral, no last node and no tail.
The total energy is not bounded by it, because the exchange has the other sign. One nucleus is the case $Z_2=0$ with any $R$; the orbitals are then axial and not forced to be spherical.
*Quadrature.* With $n$ by $l$ functions for the orbitals and $n'$ by $l'$ for the potential, $A$ and $\int v_pf_if_j\,\mathrm{d}\mathbf r$ are integrals of polynomials of degree at most $2n'$ and $2n+n'$ in $x$, $2l'$ and $2l+l'$ in $\eta$. Gauss rules with $\max(n'+1,\,n+\lceil(n'+2)/2\rceil)$ and $\max(l'+1,\,l+\lceil(l'+2)/2\rceil)$ nodes are exact for them. With fewer than $n'$ nodes in $x$ the functions with $l=0$ alone make $A$ rank deficient in exact arithmetic; rounding can hide this.
