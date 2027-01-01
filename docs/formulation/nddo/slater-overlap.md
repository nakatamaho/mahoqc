# Slater functions and their overlap integrals

M14, part A, proposed on 2027-01-01 by an AI agent, reviewed and judged by AI agents and accepted by the owner on that day. Overlap integrals of s and p functions on two atoms with any principal quantum numbers and exponents. See the [derivation](../../derivations/nddo/slater-overlap.md), the [notes](../../notes/nddo/m14-pm6-notes.md) and the [design](../../design/nddo.md). Lengths and exponents are in any one unit of length and its inverse.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`STO-EQ-001`](#sto-eq-001) | Slater function | [`STO-EQ-001`](#sto-eq-001) |
| [`STO-EQ-002`](#sto-eq-002) | Real harmonics of s and p functions | [`STO-EQ-002`](#sto-eq-002) |
| [`STO-EQ-003`](#sto-eq-003) | Reduced variables of a pair | [`STO-EQ-003`](#sto-eq-003) |
| [`STO-EQ-004`](#sto-eq-004) | Overlap integral as a finite sum | [`STO-EQ-004`](#sto-eq-004) |
| [`STO-EQ-005`](#sto-eq-005) | Polynomials of the five kinds | [`STO-EQ-005`](#sto-eq-005) |
| [`STO-EQ-006`](#sto-eq-006) | Auxiliary integral over the second variable | [`STO-EQ-006`](#sto-eq-006) |
| [`STO-EQ-007`](#sto-eq-007) | Series with positive terms | [`STO-EQ-007`](#sto-eq-007) |
| [`STO-EQ-008`](#sto-eq-008) | Bound of the sum of absolute values | [`STO-EQ-008`](#sto-eq-008) |
| [`STO-EQ-009`](#sto-eq-009) | Overlap between s and p functions of two atoms | [`STO-EQ-009`](#sto-eq-009) |

<a id="symbols"></a>
## Symbols

They hold in the documents under `nddo/` only.

| Symbol | Meaning |
| --- | --- |
| $n$, $\zeta$ | Principal quantum number and exponent of a Slater function; $n$ and $\zeta$ may differ between the s and the p functions of an atom. $\zeta$ is not the total exponent of a Gaussian pair |
| $\mathbf e$, $R$ | Unit vector from atom $A$ to atom $B$ and their distance, $R>0$ |
| $x,y,z$ | In the **local frame** of a pair: $z$ along $\mathbf e$, the same directions on both atoms |
| $p$, $q$ | Half the sum and half the difference of the exponents times $R$; no orbital indices |
| $u$, $s$, $t$ | Bound variables with $s+t=2$; the letter s in a subscript is an s function |
| $w_{kij}$ | Coefficients of a polynomial in $u,s,t$ |
| $\iota,\iota'$ | Cartesian directions of p functions |

## Functions

<a id="sto-as-001"></a>**STO-AS-001.** The functions are real, $\zeta>0$, $n\ge1$ for s and $n\ge2$ for p, $n$ an integer. The [PM6 paper](../../references/bibliography.md#stewart-2007) uses $n\le6$.

<a id="sto-eq-001"></a>
**Equation `STO-EQ-001`**

$$
\phi_{n\ell m}(\mathbf r)=\mathcal N_n(\zeta)r^{n-1}e^{-\zeta r}Y_{\ell m}(\mathbf r/r),\qquad \mathcal N_n(\zeta)=\frac{(2\zeta)^{n+1/2}}{\sqrt{(2n)!}} .
$$

<a id="sto-eq-002"></a>
**Equation `STO-EQ-002`**

$$
Y_{\mathrm s}=\frac{1}{\sqrt{4\pi}},\qquad Y_{\iota}=\sqrt{\frac{3}{4\pi}}\frac{r_{\iota}}{r},\qquad \iota\in\{x,y,z\} .
$$

The order on an atom is s, $p_x$, $p_y$, $p_z$.

## Overlap in the local frame

Function $a$ with $n_a,\zeta_a$ is on atom $A$, function $b$ with $n_b,\zeta_b$ on atom $B$.

<a id="sto-eq-003"></a>
**Equation `STO-EQ-003`**

$$
p=\tfrac12R(\zeta_a+\zeta_b),\qquad q=\tfrac12R(\zeta_a-\zeta_b) .
$$

Five integrals are not zero: $S_{\mathrm{ss}}$, $S_{\mathrm sz}$, $S_{z\mathrm s}$, $S_{zz}$ and $S_{xx}=S_{yy}$. Each is

<a id="sto-eq-004"></a>
**Equation `STO-EQ-004`**

$$
S=\mathcal N_{n_a}(\zeta_a)\mathcal N_{n_b}(\zeta_b)\Bigl(\frac R2\Bigr)^{n_a+n_b+1}e^{-p}\sum_{kij}w_{kij}\frac{k!}{p^{k+1}}B_{ij}(q),
$$

where $w_{kij}$ is the coefficient of $u^ks^it^j$ in the polynomial $W$ of its kind:

<a id="sto-eq-005"></a>
**Equation `STO-EQ-005`**

$$
\begin{aligned}
W_{\mathrm{ss}}&=\tfrac12(u+s)^{n_a}(u+t)^{n_b}, & g_a&=s+\tfrac12u(s-t),\\
W_{\mathrm sz}&=\tfrac{\sqrt3}{2}(u+s)^{n_a}(u+t)^{n_b-1}g_b, & g_b&=-t+\tfrac12u(s-t),\\
W_{z\mathrm s}&=\tfrac{\sqrt3}{2}(u+s)^{n_a-1}(u+t)^{n_b}g_a, &&\\
W_{zz}&=\tfrac32(u+s)^{n_a-1}(u+t)^{n_b-1}g_ag_b, &&\\
W_{xx}&=\tfrac34(u+s)^{n_a-1}(u+t)^{n_b-1}u(u+2)st . &&
\end{aligned}
$$

<a id="sto-eq-006"></a>
**Equation `STO-EQ-006`**

$$
B_{ij}(q)=\frac{2^{i+j+1}i!j!}{(i+j+1)!}e^{-|q|}M(c+1,i+j+2,2|q|),\qquad c=j\text{ for }q\ge0,\quad c=i\text{ for }q<0 .
$$

<a id="sto-eq-007"></a>
**Equation `STO-EQ-007`**

$$
M(a,b,x)=\sum_{m=0}^{\infty}\frac{a(a+1)\cdots(a+m-1)}{b(b+1)\cdots(b+m-1)}\frac{x^m}{m!} .
$$

For $x\ge0$ no term is negative, and $a<b$, so that $1\le M\le e^x$. The expansion in $u,s,t$ has no large terms that cancel:

<a id="sto-eq-008"></a>
**Equation `STO-EQ-008`**

$$
\mathcal N_{n_a}\mathcal N_{n_b}\Bigl(\frac R2\Bigr)^{n_a+n_b+1}e^{-p}\sum_{kij}|w|_{kij}\frac{k!}{p^{k+1}}B_{ij}(q)\le\begin{cases}1&\text{for ss and }xx,\\\sqrt3&\text{for s}z\text{ and }z\text{s},\\3&\text{for }zz .\end{cases}
$$

Here $|w|$ belongs to the polynomials in which $g_a$ and $g_b$ have only positive coefficients, $s+\tfrac12u(s+t)$ and $t+\tfrac12u(s+t)$. This holds for every $R$, $n$ and $\zeta$. It bounds the exact terms. If each of them is formed with a small relative error, the absolute error is small too, but not the relative error near a zero of the integral. How they are formed without leaving the range of a number is a matter of the [design](../../design/nddo.md#numerical-choices), with [`STO-EQ-110`](../../derivations/nddo/slater-overlap.md#sto-eq-110).

## Overlap in the molecular frame

<a id="sto-eq-009"></a>
**Equation `STO-EQ-009`**

$$
S_{\mathrm s\iota'}=e_{\iota'}S_{\mathrm sz},\qquad S_{\iota\mathrm s}=e_{\iota}S_{z\mathrm s},\qquad S_{\iota\iota'}=e_{\iota}e_{\iota'}(S_{zz}-S_{xx})+\delta_{\iota\iota'}S_{xx} .
$$

The first index belongs to atom $A$. No local axes across $\mathbf e$ are needed. On one atom the functions of this milestone are orthonormal.
