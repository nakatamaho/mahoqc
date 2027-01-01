# Overlap of Slater functions in elliptic coordinates

M14, part A, proposed on 2027-01-01 by an AI agent, reviewed and judged by AI agents and accepted by the owner on that day. Independent derivation of the [formulation](../../formulation/nddo/slater-overlap.md), whose symbols and assumption [STO-AS-001](../../formulation/nddo/slater-overlap.md#sto-as-001) are used. Starting point are the function of the [PM6 paper](../../references/bibliography.md#stewart-2007), p. 1179, and the definition of an overlap integral; the papers give no formula for it. Exact program: [`verify_slater_overlap.py`](../../../tools/symbolic/verify_slater_overlap.py).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`STO-EQ-101`](#sto-eq-101) | Radial integral | [`STO-EQ-001`](../../formulation/nddo/slater-overlap.md#sto-eq-001) |
| [`STO-EQ-102`](#sto-eq-102) | Elliptic coordinates | [`STO-EQ-003`](../../formulation/nddo/slater-overlap.md#sto-eq-003) |
| [`STO-EQ-103`](#sto-eq-103) | Distances, axis coordinate and volume | [`STO-EQ-004`](../../formulation/nddo/slater-overlap.md#sto-eq-004) |
| [`STO-EQ-104`](#sto-eq-104) | Integral over two variables | [`STO-EQ-004`](../../formulation/nddo/slater-overlap.md#sto-eq-004) |
| [`STO-EQ-105`](#sto-eq-105) | Variables with positive factors | [`STO-EQ-005`](../../formulation/nddo/slater-overlap.md#sto-eq-005) |
| [`STO-EQ-106`](#sto-eq-106) | Integral over eta | [`STO-EQ-006`](../../formulation/nddo/slater-overlap.md#sto-eq-006) |
| [`STO-EQ-107`](#sto-eq-107) | Majorants of the axis factors | [`STO-EQ-008`](../../formulation/nddo/slater-overlap.md#sto-eq-008) |
| [`STO-EQ-108`](#sto-eq-108) | Coinciding centers | [`STO-EQ-004`](../../formulation/nddo/slater-overlap.md#sto-eq-004) |
| [`STO-EQ-109`](#sto-eq-109) | Closed forms for equal exponents | [`STO-EQ-004`](../../formulation/nddo/slater-overlap.md#sto-eq-004) |
| [`STO-EQ-110`](#sto-eq-110) | Prefactor in $p$ and $q$ | [`STO-EQ-004`](../../formulation/nddo/slater-overlap.md#sto-eq-004) |

## Normalization

<a id="sto-eq-101"></a>
**Equation `STO-EQ-101`**

$$
\int_0^{\infty}r^{2n}e^{-2\zeta r}\mathrm{d}r=\frac{(2n)!}{(2\zeta)^{2n+1}} .
$$

With normalized harmonics this gives the constant of [`STO-EQ-001`](../../formulation/nddo/slater-overlap.md#sto-eq-001) (STO-TR-001).

## Coordinates

Put $A$ at the origin and $B$ at $(0,0,R)$. With the distances $r_a,r_b$ to both atoms let

<a id="sto-eq-102"></a>
**Equation `STO-EQ-102`**

$$
\xi=\frac{r_a+r_b}{R}\in[1,\infty),\qquad \eta=\frac{r_a-r_b}{R}\in[-1,1],\qquad \varphi\in[0,2\pi) .
$$

Then

<a id="sto-eq-103"></a>
**Equation `STO-EQ-103`**

$$
r_a=\tfrac R2(\xi+\eta),\quad r_b=\tfrac R2(\xi-\eta),\quad z=\tfrac R2(1+\xi\eta),\quad z-R=\tfrac R2(\xi\eta-1),\quad \mathrm{d}V=\Bigl(\tfrac R2\Bigr)^3(\xi^2-\eta^2)\mathrm{d}\xi\mathrm{d}\eta\mathrm{d}\varphi ,
$$

and $x^2+y^2=(R/2)^2(\xi^2-1)(1-\eta^2)$. The exponential is $e^{-\zeta_ar_a-\zeta_br_b}=e^{-p\xi-q\eta}$. The angular factors are $z/r_a$ on $A$ and $(z-R)/r_b$ on $B$, because $z$ has the same direction on both atoms; the overlap of two $p_z$ functions is therefore positive at small and negative at large distance.

Integration over $\varphi$ gives $2\pi$, or $\pi$ with $\cos^2\varphi$ for two $p_x$ functions:

<a id="sto-eq-104"></a>
**Equation `STO-EQ-104`**

$$
S=\mathcal N_{n_a}\mathcal N_{n_b}\Bigl(\frac R2\Bigr)^{n_a+n_b+1}\int_1^{\infty}\mathrm{d}\xi\int_{-1}^{1}\mathrm{d}\eta\ W e^{-p\xi-q\eta} .
$$

For ss, $W=\tfrac12(\xi+\eta)^{n_a}(\xi-\eta)^{n_b}$. A $p_z$ function on $A$ replaces one factor $\xi+\eta$ by $\sqrt3(1+\xi\eta)$, one on $B$ replaces $\xi-\eta$ by $\sqrt3(\xi\eta-1)$. Two $p_x$ functions give $\tfrac34(\xi+\eta)^{n_a-1}(\xi-\eta)^{n_b-1}(\xi^2-1)(1-\eta^2)$. Since $n\ge1$ for s and $n\ge2$ for p, $W$ is a polynomial (STO-TR-002).

## Variables without cancellation

An expansion in powers of $\xi$ and $\eta$ has alternating terms. For $S_{\mathrm sz}$ with $n=6$ on both atoms, exponents 6.0 and 1.1 per bohr and 6 Å their absolute sum is $8\cdot10^3$, with a result below one (measured). The factors are positive, however, and stay so in the variables

<a id="sto-eq-105"></a>
**Equation `STO-EQ-105`**

$$
u=\xi-1\ge0,\qquad s=1+\eta\ge0,\qquad t=1-\eta\ge0,\qquad s+t=2 .
$$

Then $\xi+\eta=u+s$, $\xi-\eta=u+t$, $(\xi^2-1)(1-\eta^2)=u(u+2)st$, and $1+\xi\eta=g_a$, $\xi\eta-1=g_b$ of [`STO-EQ-005`](../../formulation/nddo/slater-overlap.md#sto-eq-005), where $\eta=\tfrac12(s-t)$ was used once (STO-TR-003). With $e^{-p\xi}=e^{-p}e^{-pu}$ and $\int_0^{\infty}u^ke^{-pu}\mathrm{d}u=k!/p^{k+1}$ the sum [`STO-EQ-004`](../../formulation/nddo/slater-overlap.md#sto-eq-004) follows, with

<a id="sto-eq-106"></a>
**Equation `STO-EQ-106`**

$$
B_{ij}(q)=\int_{-1}^{1}(1+\eta)^i(1-\eta)^je^{-q\eta}\mathrm{d}\eta=2^{i+j+1}e^{q}\int_0^1y^i(1-y)^je^{-2qy}\mathrm{d}y .
$$

The last integral is $\frac{i!j!}{(i+j+1)!}M(i+1,i+j+2,-2q)$, by expansion of the exponential and $\int_0^1y^{i+m}(1-y)^j\mathrm{d}y=(i+m)!j!/(i+j+m+1)!$. For $q<0$ the argument is positive. For $q\ge0$ the substitution $y\to1-y$ exchanges $i$ and $j$ and turns the exponent round, which gives $e^{-q}M(j+1,i+j+2,2q)$. This is [`STO-EQ-006`](../../formulation/nddo/slater-overlap.md#sto-eq-006) (STO-TR-004).

## Bound of the terms

Replace $g_a$ and $g_b$ by the same expressions with positive signs. Since $s+t=2$,

<a id="sto-eq-107"></a>
**Equation `STO-EQ-107`**

$$
s+\tfrac12u(s+t)=u+s=\frac{2r_a}{R},\qquad t+\tfrac12u(s+t)=u+t=\frac{2r_b}{R} .
$$

The majorant of a cosine is one. The sum of absolute values is then $\sqrt3$ for each p function of the kinds s$z$, $z$s, $zz$, times the overlap of two normalized functions without angular dependence. That overlap is at most one by the Cauchy–Schwarz inequality. For ss and $xx$ all terms are positive and the sum is the integral itself. This is [`STO-EQ-008`](../../formulation/nddo/slater-overlap.md#sto-eq-008) (STO-TR-005).

This bounds the exact terms. It does not say that a program can form them: single factors can leave the range of a number. Since $\zeta_aR=p+q$ and $\zeta_bR=p-q$, the prefactor is

<a id="sto-eq-110"></a>
**Equation `STO-EQ-110`**

$$
\mathcal N_{n_a}(\zeta_a)\mathcal N_{n_b}(\zeta_b)\Bigl(\frac R2\Bigr)^{n_a+n_b+1}=\frac{(p+q)^{n_a+1/2}(p-q)^{n_b+1/2}}{\sqrt{(2n_a)!(2n_b)!}} .
$$

With $q=\tau p$, $|\tau|<1$, the term with $u^k$ has the power $p^{n_a+n_b-k}$, and no $k$ is above $n_a+n_b$. So no term has a negative power of $R$ (STO-TR-001).

## Checks

For $R\to0$ every negative power of $R$ must vanish, and

<a id="sto-eq-108"></a>
**Equation `STO-EQ-108`**

$$
\lim_{R\to0}S=\mathcal N_{n_a}(\zeta_a)\mathcal N_{n_b}(\zeta_b)\frac{(n_a+n_b)!}{(\zeta_a+\zeta_b)^{n_a+n_b+1}}
$$

for ss, $zz$ and $xx$, and zero for s$z$ and $z$s. This one-center integral is obtained without the coordinates above (STO-TR-006). For equal exponents $q=0$, $p=\zeta R$ and

<a id="sto-eq-109"></a>
**Equation `STO-EQ-109`**

$$
\begin{aligned}
S_{1\mathrm s1\mathrm s}&=e^{-p}\bigl(1+p+\tfrac13p^2\bigr), & S_{2\mathrm s2\mathrm s}&=e^{-p}\bigl(1+p+\tfrac49p^2+\tfrac19p^3+\tfrac1{45}p^4\bigr),\\
S_{2z2z}&=e^{-p}\bigl(1+p+\tfrac15p^2-\tfrac2{15}p^3-\tfrac1{15}p^4\bigr), & S_{2x2x}&=e^{-p}\bigl(1+p+\tfrac25p^2+\tfrac1{15}p^3\bigr)
\end{aligned}
$$

(STO-TR-007).

## Molecular frame

A p function with direction $\iota$ is the component $e_{\iota}$ of $p_z$ plus a part across $\mathbf e$. The part across has an overlap only with the parallel part of the other atom, $S_{xx}$ for every direction across. Hence $S_{\iota\iota'}=e_{\iota}e_{\iota'}S_{zz}+(\delta_{\iota\iota'}-e_{\iota}e_{\iota'})S_{xx}$, which is [`STO-EQ-009`](../../formulation/nddo/slater-overlap.md#sto-eq-009).
