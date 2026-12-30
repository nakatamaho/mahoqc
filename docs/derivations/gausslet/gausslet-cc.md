# Coupled cluster in the product basis of gausslets: derivations

G6, 2026-12-30, accepted by the owner on 2026-12-30; reviewed once by AI and [corrected](../../notes/gausslet/g6-gausslet-cc-notes.md#review). See the
[notes](../../notes/gausslet/g6-gausslet-cc-notes.md),
[notation](../../formulation/notation.md#gausslet-cc-notation),
[normative results](../../formulation/gausslet/gausslet-cc.md),
[design](../../design/gausslet-cc.md) and
[verification plan](../../verification/gausslet-cc.md).
All derivations are MahoQC's own, from the [equations of M9](../../formulation/cc/cc.md), the [results of G5](../../formulation/gausslet/gausslet-mp2.md) and elementary analysis. No paper on corrections of coupled cluster for a finite basis was read.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`GCL-EQ-101`](#gcl-eq-101) | Doubles energy as a minimum, to third order | [`GCL-EQ-006`](../../formulation/gausslet/gausslet-cc.md#gcl-eq-006) |
| [`GCL-EQ-102`](#gcl-eq-102) | What the correction leaves out, in third order | [`GCL-EQ-006`](../../formulation/gausslet/gausslet-cc.md#gcl-eq-006) |
| [`GCL-EQ-104`](#gcl-eq-104) | The ladder on the sites | [`GCL-EQ-003`](../../formulation/gausslet/gausslet-cc.md#gcl-eq-003) |
| [`GCL-EQ-105`](#gcl-eq-105) | Action of the residual on a vector | [`GCL-EQ-003`](../../formulation/gausslet/gausslet-cc.md#gcl-eq-003) |
| [`GCL-EQ-106`](#gcl-eq-106) | Variance of the ratio | [`GCL-EQ-009`](../../formulation/gausslet/gausslet-cc.md#gcl-eq-009) |
| [`GCL-EQ-107`](#gcl-eq-107) | Reference for He: functions of the three distances | [`GCL-EQ-107`](#gcl-eq-107) |
| [`GCL-EQ-108`](#gcl-eq-108) | Reference for two electrons: correlated Gaussians, overlap and moments | [`GCL-EQ-108`](#gcl-eq-108) |
| [`GCL-EQ-109`](#gcl-eq-109) | The same: kinetic and Coulomb elements | [`GCL-EQ-109`](#gcl-eq-109) |
| [`GCL-EQ-110`](#gcl-eq-110) | Test in the whole space: the ladder in the blocks of the reflections | [`GCL-EQ-110`](#gcl-eq-110) |

## Energy outside of the active space

**GCL-TR-001.** *Assumptions:* real orbitals; a stationary Hartree–Fock determinant, so $f_{ia}=0$; $\mathcal A$ positive on the empty space; and that solution of the equations, in the active space and in the whole one, which goes to zero with $w$. $w$ is the fluctuation potential, that is the interaction beyond $F$; orders are powers of $w$ for a **fixed** splitting of the space. $\langle\cdot,\cdot\rangle$ is the scalar product of [`CC-EQ-022`](../../formulation/cc/cc.md#cc-eq-022) for doubles, $g$ the source, $\mathcal A$ the operator of the pair equation for all pairs. $g$ and the doubles are of first order, the singles of second order. Up to terms of third order the doubles equation of [`CC-EQ-020`](../../formulation/cc/cc.md#cc-eq-020) is therefore linear, $g+(\mathcal A+w)t=0$, with $\mathcal A$ and $w$ symmetric in this product; singles and products of doubles change the energy only in fourth order. So in **any** space, with $J[t]=2\langle g,t\rangle+\langle t,(\mathcal A+w)t\rangle$,

<a id="gcl-eq-101"></a>
**Equation `GCL-EQ-101`**

$$
E=\min_tJ[t]+O(w^4).
$$

**GCL-TR-002.** Let $t_{\rm p}$ be the CCSD doubles of the active space, zero outside. In the whole space $\nabla J/2=g+(\mathcal A+w)t_{\rm p}$ at $t_{\rm p}$ is zero inside of $X$ and $\mathcal Q$ outside, both up to $O(w^3)$, and $J[t_{\rm p}]=E_{\rm act}+O(w^4)$. Hence $E=E_{\rm act}+\min_d\{2\langle\mathcal Q,d\rangle+\langle d,(\mathcal A+w)d\rangle\}+O(w^4)$, $d$ in the **whole** empty space. Without $w$ in the brackets the minimum is $\Delta E_{\rm D}$ of [`GCL-EQ-006`](../../formulation/gausslet/gausslet-cc.md#gcl-eq-006), and $w$ enters first with its value at that minimum:

<a id="gcl-eq-102"></a>
**Equation `GCL-EQ-102`**

$$
E=E_{\rm act}+\Delta E_{\rm D}+\Delta E_{\rm S}+\langle d,w\,d\rangle+O(w^4),\qquad d=-\mathcal A^{-1}\mathcal Q .
$$

- $F$ couples $X$ with the rest, so $d$ has a part **inside** of $X$ too, although $\mathcal Q$ has none. The missing term contains it.
- $\Delta E_{\rm S}$ is itself of fourth order. It is kept because it costs one linear equation; other terms of that order are missing.
- $w$ contains the repulsion of the two electrons. For a $d$ that is concentrated where they meet, a positive missing term is expected, so a result that is too low. That is an expectation; the pilot finds it.
- The missing term has the same two factors $d$ as $\Delta E_{\rm D}=-\langle d,\mathcal Ad\rangle$, with $w$ in the place of $\mathcal A$. That is the reason to estimate it as a part of the correction. How large the part is, orders do not say; it is measured.
- [`GCL-EQ-008`](../../formulation/gausslet/gausslet-cc.md#gcl-eq-008) has the ratio of two steps with an approximate inverse and not $\Delta E_{\rm D}$. That the approximation nearly cancels in the ratio is measured, not derived.

<a id="gcl-tr-003"></a>
**GCL-TR-003.** *Why the factor is not one.* Without singles the main part of $\mathcal Q^{ij}$ is $\Pi(\mathcal V\circ\Psi^{ij})\Pi$, that of the residual of the second-order energy is $\Pi(\mathcal V\circ c_ic_j^{\mathsf T})\Pi$. The active space has already lowered $\Psi^{ij}$ below $c_ic_j^{\mathsf T}$ where the electrons meet. There the source is smaller, and its square enters the energy. $f$ is this effect, computed. For two electrons CCSD is exact, so the whole-basis calculation of the [plan](../../verification/gausslet-cc.md#oracles) shows the full error of the method there.

## Residual on the sites

**GCL-TR-004.** Dressed integrals [`CC-EQ-005`](../../formulation/cc/cc.md#cc-eq-005) are formed with $\tilde\Pi$ for creation and $y,x$ for annihilation indices. For $(\mu\nu|\lambda\kappa)=\delta_{\mu\nu}\delta_{\lambda\kappa}\mathcal V_{\mu\lambda}$ the source and the ladder of [`CC-EQ-020`](../../formulation/cc/cc.md#cc-eq-020) are

<a id="gcl-eq-104"></a>
**Equation `GCL-EQ-104`**

$$
(ai|bj)^\sim+\sum_{cd}(ac|bd)^\sim t_{ij}^{cd}
=\sum_{\mathbf i\mathbf k}(\tilde\Pi^{\mathsf T}x_a)_{\mathbf i}\,\mathcal V_{\mathbf i\mathbf k}\Bigl[y_{\mathbf ii}y_{\mathbf kj}+\sum_{cd}x_{\mathbf ic}x_{\mathbf kd}t_{ij}^{cd}\Bigr]\,(\tilde\Pi^{\mathsf T}x_b)_{\mathbf k}.
$$

$x_a$, $x_b$ are any two functions of the empty space, $x_c$, $x_d$ active ones.

The other terms of [`CC-EQ-020`](../../formulation/cc/cc.md#cc-eq-020):

- $\sum_{kl}t_{kl}^{ab}[\dots]$, $t_{ik}^{ab}\mathcal F_{kj}$: $a$ and $b$ are both on an amplitude, so they vanish unless both are active.
- $t_{ij}^{ac}\mathcal F_{bc}$ and the terms with $\mathcal C$ and $\mathcal D$: **one** free index is on an amplitude and is active, the other one is free. The parts of $\mathcal F_{bc}$, $\mathcal C$, $\mathcal D$ that are quadratic in amplitudes have this index on an amplitude too and drop out; what remains is linear in the dressed integrals and gives [`GCL-EQ-004`](../../formulation/gausslet/gausslet-cc.md#gcl-eq-004). For $a$ free and $b$ active the Fock part of $\zeta^{ij}_b$ comes from $\Lambda_{ji}^{ba}$, its parts with $\mathcal C$ and $\mathcal D$ from $\Lambda_{ij}^{ab}$; the other halves give the mirror image.
- In [`CC-EQ-019`](../../formulation/cc/cc.md#cc-eq-019) the second and the fourth term have $a$ on an amplitude; the first and the third give [`GCL-EQ-005`](../../formulation/gausslet/gausslet-cc.md#gcl-eq-005).

$\mathcal K^{ij}$ has elements between active functions as well, which are not those of the whole equation because the dropped terms are missing; $P\mathcal K^{ij}P$ removes them. Its matrix $B^{ij}=X^{\mathsf T}\mathcal K^{ij}X$ follows from the arrays of the active space, as minus the sum of the dropped terms, since the whole residual vanishes there.

**GCL-TR-005.** *Action.* With $\hat z=\tilde\Pi^{\mathsf T}z$

<a id="gcl-eq-105"></a>
**Equation `GCL-EQ-105`**

$$
\begin{aligned}
\mathcal Q^{ij}z={}&\tilde\Pi\Bigl[y_i\circ\mathcal V(y_j\circ\hat z)+\sum_ax_a\circ\sum_bt_{ij}^{ab}\,\mathcal V(x_b\circ\hat z)\Bigr]
+\sum_b\zeta_b^{ij}(x_b\cdot z)+\sum_bx_b(\zeta_b^{ji}\cdot z)-XB^{ij}X^{\mathsf T}z .
\end{aligned}
$$

The potentials $\mathcal V(x_b\circ\hat z)$ and $\mathcal V(y_j\circ\hat z)$ are the same for **all** pairs. So one application to one vector costs $n_o+M_{\rm act}$ actions of $\mathcal V$, whatever the number of pairs, and one sample of [`GCL-EQ-009`](../../formulation/gausslet/gausslet-cc.md#gcl-eq-009) with $n_\tau$ exponentials $(n_\tau+1)(n_o+M_{\rm act})$. The vectors $\zeta$ need $2n_oM_{\rm act}+O(n_o^2)$ actions once.

**GCL-TR-006.** *Ratio.* Assumed: **fixed** lengths $\theta,\theta'$, vectors independent of each other and of those of G5, and a small relative scatter of $\bar q'$. $q$ and $q'$ of one vector are quadratic forms in the same signs. The estimate $\hat f=\bar q/\bar q'$ deviates from $f$ by $(\bar q-f\bar q')/\bar q'$, so to first order

<a id="gcl-eq-106"></a>
**Equation `GCL-EQ-106`**

$$
\operatorname{Var}\hat f=\frac{\operatorname{Var}q+f^2\operatorname{Var}q'-2f\operatorname{Cov}(q,q')}{n_f\langle q'\rangle^2}.
$$

If the matrices $\mathcal Q$ and $\mathcal R$ were proportional, this would be zero. They differ slowly over the molecule, and the correlation of $q$ and $q'$ is high; how high is measured. The estimate [`GCL-EQ-009`](../../formulation/gausslet/gausslet-cc.md#gcl-eq-009) replaces the variances by those of the samples. In the next order a quotient of means has the bias $(f\operatorname{Var}q'-\operatorname{Cov}(q,q'))/(n_f\langle q'\rangle^2)$. The scatter of the lengths themselves changes each lowering in second order only; it and the product of the two variances in $\sigma_{\rm cc}$ are left out.

## Test in the whole space

**GCL-TR-009.** *Ladder by reflections.* The [reflections of G5](gausslet-mp2.md#gmp-eq-107) form a group of $g=2,4,8$ elements $\rho$, whose characters $\varsigma(\rho)=\pm1$ name the blocks. For a site $\mathbf r$ let $s_{\mathbf r}$ be the number of $\rho$ that leave it where it is. The functions of a block are $(g\,s_{\mathbf r})^{-1/2}\sum_\rho\varsigma(\rho)\,\delta_{\rho\mathbf r}$, one for each set of images; those with a mirror that fixes $\mathbf r$ and has $\varsigma=-1$ vanish. For a matrix with $A(\rho\mathbf r,\rho\mathbf r')=A(\mathbf r,\mathbf r')$ the elements in the block and their inversion are $A^\varsigma_{\mathbf r\mathbf r'}=(s_{\mathbf r}s_{\mathbf r'})^{-1/2}\sum_\rho\varsigma(\rho)A(\mathbf r,\rho\mathbf r')$ and $A(\mathbf r,\rho\mathbf r')=g^{-1}(s_{\mathbf r}s_{\mathbf r'})^{1/2}\sum_\varsigma\varsigma(\rho)A^\varsigma_{\mathbf r\mathbf r'}$. $\mathcal V$ and $\Psi^{ij}$ both are such matrices, and the product of two characters is the character of $\varsigma\varsigma'$. So

<a id="gcl-eq-110"></a>
**Equation `GCL-EQ-110`**

$$
\left(\mathcal V\circ\Psi\right)^{\varsigma}_{\mathbf r\mathbf r'}=\frac{\sqrt{s_{\mathbf r}s_{\mathbf r'}}}{g}\sum_{\varsigma'}\mathcal V^{\varsigma\varsigma'}_{\mathbf r\mathbf r'}\,\Psi^{\varsigma'}_{\mathbf r\mathbf r'} ,
$$

with zero for functions that vanish. With this product [`CC-EQ-019`](../../formulation/cc/cc.md#cc-eq-019) to [`CC-EQ-021`](../../formulation/cc/cc.md#cc-eq-021) are solved with **all** orbitals of the empty space, block by block: in $\Omega_{ij}^{ab}$ both virtual orbitals are in the same block, singles are in the even one. No matrix is larger than the largest block. As in G5 this is a test and no method. The product is compared with that on all sites in the [small sets](../../verification/gausslet-cc.md#part-c-record).

## Reference energies for two electrons

Both give upper values of the exact energy; neither has gausslets nor a series over angular momenta.

**GCL-TR-007.** *He.* With $s=r_1+r_2$, $t=r_1-r_2$, $u=r_{12}$ and $\phi=e^{-\zeta s}s^lt^{2m}u^n$, $l+2m+n\le W$, the volume element is proportional to $u(s^2-t^2)\,\mathrm ds\,\mathrm du\,\mathrm dt$ for $0\le t\le u\le s$. Integration over $t$, then $u$, then $s$ gives for every element a sum of

<a id="gcl-eq-107"></a>
**Equation `GCL-EQ-107`**

$$
\int_0^\infty\mathrm ds\int_0^s\mathrm du\int_0^u\mathrm dt\;e^{-2\zeta s}s^at^bu^c=\frac{(a+b+c+2)!}{(b+1)(b+c+2)(2\zeta)^{a+b+c+3}} .
$$

With $\phi_s=\partial\phi/\partial s$ and so on, the kinetic form is $\int[u(s^2-t^2)(\phi_s\phi'_s+\phi_t\phi'_t+\phi_u\phi'_u)+s(u^2-t^2)(\phi_u\phi'_s+\phi_s\phi'_u)+t(s^2-u^2)(\phi_u\phi'_t+\phi_t\phi'_u)]$, the norm $\int u(s^2-t^2)\phi\phi'$ and the potential $\int[-4Zsu+s^2-t^2]\phi\phi'$; the cross terms follow from the chain rule for the three distances. $\zeta$ is varied.

**GCL-TR-008.** *Two electrons and nuclei on an axis.* $\phi=\exp(-a|\mathbf r_1-\mathbf A|^2-b|\mathbf r_2-\mathbf B|^2-c|\mathbf r_1-\mathbf r_2|^2)$, summed over the exchange of the electrons and the reflection of the molecule. Let $\mathsf N$ be the $2\times2$ matrix of the quadratic form of $\phi$ in $(\mathbf r_1,\mathbf r_2)$, with $a+c$, $b+c$ on the diagonal and $-c$ beside it, $v=(aA,bB)$ its linear part on the axis, $k=aA^2+bB^2$; $\mathsf N',v',k'$ those of a second function, $\mathsf M=\mathsf N+\mathsf N'$, $\mu=\mathsf M^{-1}(v+v')$. $\mathsf N$ and $\mathsf N'$ must be positive definite. The product is a normal distribution with the mean $\mu$ and the covariance $\frac12\mathsf M^{-1}$ for each direction:

<a id="gcl-eq-108"></a>
**Equation `GCL-EQ-108`**

$$
\langle\phi|\phi'\rangle=\left(\frac{\pi^2}{\det\mathsf M}\right)^{3/2}\exp\left[(v+v')\cdot\mu-k-k'\right].
$$

<a id="gcl-eq-109"></a>
**Equation `GCL-EQ-109`**

$$
\begin{aligned}
\frac{\langle\phi|T|\phi'\rangle}{\langle\phi|\phi'\rangle}&=2\sum_{e=1,2}\left[\tfrac32\left(\mathsf N\mathsf M^{-1}\mathsf N'\right)_{ee}+(\mathsf N\mu-v)_e(\mathsf N'\mu-v')_e\right],\\
\frac{\langle\phi|\,|g_1\mathbf r_1+g_2\mathbf r_2-\mathbf R|^{-1}|\phi'\rangle}{\langle\phi|\phi'\rangle}&=\frac{\operatorname{erf}\left(d/\sqrt\sigma\right)}{d},\qquad \sigma=g\cdot\mathsf M^{-1}g,\quad d=|g\cdot\mu-R| ,
\end{aligned}
$$

with $g=(1,0)$ or $(0,1)$ for a nucleus and $g=(1,-1)$, $R=0$ for the repulsion; for $d=0$ the quotient is its limit $2/\sqrt{\pi\sigma}$. The first line is half the sum of the products of the gradients, the second the mean of $1/r$ over a normal distribution. The parameters are found by random trials, one function after the other; any choice gives an upper value.
