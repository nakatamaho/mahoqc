# Uniform one-dimensional gausslets

G0 specification, 2026-12-21; reviewed 2026-12-24, accepted by the owner on 2026-12-24. See
[notation](../notation.md#gausslet-notation), [notes and sources](../../notes/gausslet/g0-gausslet-notes.md),
[derivation](../../derivations/gausslet/gausslet.md), [design](../../design/gausslet.md)
and [verification](../../verification/gausslet.md). Only the infinite uniform
line is specified. All lattice sums run over the integers unless bounded.
The filters and basis are real; inner products conjugate their first input.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`TWV-EQ-001`](#twv-eq-001) | Synthesis circuit and columns | [`TWV-EQ-001`](#twv-eq-001) |
| [`TWV-EQ-002`](#twv-eq-002) | Parities, support and stride-three metric | [`TWV-EQ-002`](#twv-eq-002) |
| [`TWV-EQ-003`](#twv-eq-003) | Angle equations | [`TWV-EQ-003`](#twv-eq-003) |
| [`TWV-EQ-004`](#twv-eq-004) | Discrete point moments and polynomial synthesis | [`TWV-EQ-004`](#twv-eq-004) |
| [`GLT-EQ-001`](#glt-eq-001) | Normalized fine Gaussian grid | [`GLT-EQ-001`](#glt-eq-001) |
| [`GLT-EQ-002`](#glt-eq-002) | Full symmetric orthogonalization | [`GLT-EQ-002`](#glt-eq-002) |
| [`GLT-EQ-003`](#glt-eq-003) | Physical refinement and final sites | [`GLT-EQ-003`](#glt-eq-003) |
| [`GLT-EQ-004`](#glt-eq-004) | Signed weight and centered moments | [`GLT-EQ-004`](#glt-eq-004) |
| [`GLT-EQ-005`](#glt-eq-005) | Continuous defects | [`GLT-EQ-005`](#glt-eq-005) |

## Ternary synthesis

Let $V(\theta)$ act on each triple at $3j-1,3j,3j+1$. In the orthonormal
coordinates (outer sum divided by $\sqrt{2}$, center, outer difference
divided by $\sqrt{2}$), its action on a column is the matrix below.
$X$ swaps $3j+1$ with $3j+2$ for every $j$ and fixes centers. For $N\ge1$
real angles, layer one acts first; $\mathbf e_n$ is a unit impulse.

<a id="twv-eq-001"></a>
**Equation `TWV-EQ-001`**

$$
\begin{aligned}
V_{\rm cell}(\theta)&=\begin{pmatrix}\cos\theta&\sin\theta&0\\-\sin\theta&\cos\theta&0\\0&0&1\end{pmatrix},\\
U_1&=V(\theta_1),\qquad U_k=V(\theta_k)XU_{k-1}\quad(2\le k\le N),\\
c&=U_N\mathbf e_0,\qquad b^{\pm}=U_N(\mathbf e_1\pm\mathbf e_2)/\sqrt{2}.
\end{aligned}
$$

These columns and all their translates by multiples of three form a unitary
synthesis basis. For any two channel labels $y,y'$ among $c,b^+,b^-$:

<a id="twv-eq-002"></a>
**Equation `TWV-EQ-002`**

$$
\begin{aligned}
c_{-n}&=c_n, &c_n&=0\quad (|n|>3N-2),\\
b_{3-n}^{\pm}&=\pm b_n^{\pm}, &b_n^{\pm}&=0\quad (|n-3/2|>3N-1/2),\\
\sum_n y_n^{\ast} y'_{n-3j}&=\delta_{yy'}\delta_{j0}.
\end{aligned}
$$

## Angle classes

Set $s_c=0$, $s_{b^{\pm}}=3/2$. For integers $L\ge1$, $H\ge0$,
let $\mathcal Y=\{c\}$ for the White classes, or $\{c,b^+\}$ for the
three-band type I alternative. Orders are consecutive from zero; zeroth
powers are one. Require the positive scaling sum.

<a id="twv-eq-003"></a>
**Equation `TWV-EQ-003`**

$$
\begin{aligned}
R_m(y,e;\theta)&\equiv\sum_n(-1)^{en}(n-s_y)^m y_n(\theta),\\
R_m(b^{\pm},0;\theta)&=0\quad(0\le m<L),\qquad R_0(c,0;\theta)>0,\\
R_m(y,1;\theta)&=0\quad(y\in\mathcal Y,\ 0\le m<H).
\end{aligned}
$$

The maximal ordinary target is $L=N,H=0$ (including W220 at $N=2$).
The mixed scaling target is $L=N-1,H=2$ for $N=2,4,6,8,10$, respectively
W212, W432, W652, W872, W1092. The three-band example instead uses
$N=6,L=H=3$. These are minima on orders, not uniqueness claims. A resolved
filter includes its branch, ordered angles modulo $2\pi$ and channel
conventions; a label alone is not a numerical basis definition.

Scope (owner decision 2026-12-22): require the eight certified classes
W220, W440, W660, W212, W432, W652, W872 and type I six. W1092 is an
unresolved extended class. Retain v1 exhaustion as evidence; v2 search
is a later, separate design item.

By [`TWV-EQ-104`](../../derivations/gausslet/gausslet.md#twv-eq-104) and
[`TWV-EQ-105`](../../derivations/gausslet/gausslet.md#twv-eq-105), exactly
on the lattice:

<a id="twv-eq-004"></a>
**Equation `TWV-EQ-004`**

$$
\sum_k k^m c_k=\sqrt{3}\delta_{m0}\quad(0\le m<2L),\qquad
P(n)=\sqrt{3}\sum_j c_{n-3j}P(3j)\quad(\deg P<L).
$$

## Finite cascade on the line

For final spacing $a>0$ in bohr and $R\ge1$ transforms, choose the width
ratio $\rho>0$ explicitly (reference case one). The width is the standard
deviation of the amplitude profile, not its square. The norm is one, not
the height.

<a id="glt-eq-001"></a>
**Equation `GLT-EQ-001`**

$$
d=a/3^R,\qquad s=\rho d,\qquad
g_n(t)=(\pi s^2)^{-1/4}\exp[-(t-nd)^2/(2s^2)].
$$

Use the positive inverse square root of the **fine** translation-invariant
Gram operator; no periodic box or finite endpoint reorthogonalization is
part of this definition.

<a id="glt-eq-002"></a>
**Equation `GLT-EQ-002`**

$$
S(z)=\sum_n e^{-n^2/(4\rho^2)}e^{-\mathrm i nz},\qquad
q_k=\frac{1}{2\pi}\int_{-\pi}^{\pi}\frac{\cos(kz)}{\sqrt{S(z)}}\,\mathrm{d}z,
\qquad F^{[0]}_j=\sum_n q_{n-j}g_n .
$$

Apply the specified masks in fine-to-coarse order, $1\le r\le R$.

<a id="glt-eq-003"></a>
**Equation `GLT-EQ-003`**

$$
F^{[r]}_j(t)=\sum_k c^{[r]}_k F^{[r-1]}_{3j+k}(t),\qquad
G_j(t)=F^{[R]}_j(t)=G_0(t-ja),\qquad
\int_{\mathbb R} G_j^{\ast}(t)G_l(t)\,\mathrm{d}t=\delta_{jl}.
$$

This specifies a full-orthogonalization gausslet, not White's optimized
short expansion. It is even about $ja$, infinitely differentiable and
exponentially localized with all fixed derivatives. It has units
$\mathrm{bohr}^{-1/2}$. Derivatives are physical coordinate derivatives
of the Gaussian sum. The identity metric is exact in the infinite sum;
finite evaluation must measure its defect, never return it by assumption.

## Moment and sampling diagnostics

<a id="glt-eq-004"></a>
**Equation `GLT-EQ-004`**

$$
M_m=\int_{\mathbb R}(t-ja)^m G_j(t)\,\mathrm{d}t,\qquad
w_j=M_0=\frac{\sqrt a}{\sqrt{\sum_k e^{-4\pi^2\rho^2 k^2}}},\qquad M_{2m+1}=0\quad(m\ge0).
$$

The weight is the **exact signed integral**, approximately $\sqrt a$ at
unit width ratio. Neither nonconstant even moments nor continuous fitting
errors are declared zero. For test functions of at most polynomial growth
and a polynomial $P$ of degree below the smallest stage $L$, report

<a id="glt-eq-005"></a>
**Equation `GLT-EQ-005`**

$$
\begin{aligned}
E_j(f)&=\int_{\mathbb R} G_j(t) f(t)\,\mathrm{d}t-w_j f(ja),\\
D_P(t)&=P(t)-\sum_j w_j P(ja)G_j(t),\qquad
\eta_m=M_m/(w_j a^m)\quad(m>0).
\end{aligned}
$$

$D_P$ tests sampled synthesis, not the best fit. Also measure a fit with
independent coefficients. The size of $E_j$ depends on variation over the
site and its tails; see [`GLT-EQ-106`](../../derivations/gausslet/gausslet.md#glt-eq-106)
and, for products, [`GLT-EQ-107`](../../derivations/gausslet/gausslet.md#glt-eq-107).
Neither $G_j$ nor its square is a point distribution. No coordinate map,
interaction, electronic Hamiltonian or boundary basis is defined here.
