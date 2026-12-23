# Mapped gausslets, one-dimensional integrals and the Coulomb sum: derivations

G1, 2026-12-24 (reviewed 2026-12-24). See the
[notes](../../notes/gausslet/g1-mapped-integrals-notes.md),
[notation](../../formulation/notation.md#mapped-gausslet-notation),
[normative results](../../formulation/gausslet/mapped-integrals.md),
[design](../../design/gausslet-integrals.md) and
[verification](../../verification/gausslet-integrals.md).
The derivations are MahoQC's own; sources are named where an idea is theirs.
Their equation numbers are external, not MahoQC IDs.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`GCM-EQ-101`](#gcm-eq-101) | Bound of all derivatives of the density | [`GCM-EQ-001`](../../formulation/gausslet/mapped-integrals.md#gcm-eq-001) |
| [`GCM-EQ-102`](#gcm-eq-102) | Growth of the local spacing | [`GCM-EQ-001`](../../formulation/gausslet/mapped-integrals.md#gcm-eq-001) |
| [`GCM-EQ-103`](#gcm-eq-103) | Strip of analyticity of the inverse map | [`GCM-EQ-001`](../../formulation/gausslet/mapped-integrals.md#gcm-eq-001) |
| [`GCM-EQ-104`](#gcm-eq-104) | Expansion defect in the reference coordinate | [`GCM-EQ-002`](../../formulation/gausslet/mapped-integrals.md#gcm-eq-002) |
| [`GCM-EQ-105`](#gcm-eq-105) | Weights and the point-like property | [`GIN-EQ-001`](../../formulation/gausslet/mapped-integrals.md#gin-eq-001) |
| [`GCM-EQ-106`](#gcm-eq-106) | Defect of the diagonal rule on mapped functions | [`GIN-EQ-005`](../../formulation/gausslet/mapped-integrals.md#gin-eq-005) |
| [`GCM-EQ-107`](#gcm-eq-107) | Energy error of a kept space | [`GCM-EQ-004`](../../formulation/gausslet/mapped-integrals.md#gcm-eq-004) |
| [`GCM-EQ-108`](#gcm-eq-108) | Scale of the cusp error | [`GCM-EQ-108`](#gcm-eq-108) |
| [`GIN-EQ-101`](#gin-eq-101) | Derivative of a mapped function | [`GIN-EQ-002`](../../formulation/gausslet/mapped-integrals.md#gin-eq-002) |
| [`GIN-EQ-102`](#gin-eq-102) | Second form of the kinetic energy | [`GIN-EQ-002`](../../formulation/gausslet/mapped-integrals.md#gin-eq-002) |
| [`GIN-EQ-103`](#gin-eq-103) | Error of the equal-step sum | [`GIN-EQ-103`](#gin-eq-103) |
| [`GIN-EQ-104`](#gin-eq-104) | Rates of the two rules for a Gaussian factor | [`GIN-EQ-003`](../../formulation/gausslet/mapped-integrals.md#gin-eq-003) |
| [`GIN-EQ-105`](#gin-eq-105) | Pair factor as nested sums | [`GIN-EQ-004`](../../formulation/gausslet/mapped-integrals.md#gin-eq-004) |
| [`GIN-EQ-106`](#gin-eq-106) | Pair factor for sharp Gaussians | [`GIN-EQ-004`](../../formulation/gausslet/mapped-integrals.md#gin-eq-004) |
| [`CGS-EQ-101`](#cgs-eq-101) | Integral representation | [`CGS-EQ-001`](../../formulation/gausslet/mapped-integrals.md#cgs-eq-001) |
| [`CGS-EQ-102`](#cgs-eq-102) | Alias error, uniform in distance | [`CGS-EQ-002`](../../formulation/gausslet/mapped-integrals.md#cgs-eq-002) |
| [`CGS-EQ-103`](#cgs-eq-103) | One merged term for all small nodes | [`CGS-EQ-002`](../../formulation/gausslet/mapped-integrals.md#cgs-eq-002) |
| [`CGS-EQ-104`](#cgs-eq-104) | Omitted large nodes, pointwise | [`CGS-EQ-002`](../../formulation/gausslet/mapped-integrals.md#cgs-eq-002) |
| [`CGS-EQ-105`](#cgs-eq-105) | Omitted large nodes, integrated | [`CGS-EQ-105`](#cgs-eq-105) |
| [`CGS-EQ-106`](#cgs-eq-106) | Energy errors of the sum | [`CGS-EQ-106`](#cgs-eq-106) |

## The coordinate map

<a id="gcm-as-001"></a>
**GCM-AS-001.** Finitely many distinct real centers $X_A$; $\gamma$, $\ell$ and
all $c_A$ positive and finite; $X_A$ and $u_0$ of any sign. The limit
$\ell\to\infty$ only illustrates the map of one center. All statements on
integrals need a finite $\ell$: without it $x$ grows exponentially with $u$ and
high powers need not be integrable.

The single-center form with a logarithmic map and a constant floor of the
density is that of White and Lindsey ([preprint](../../references/bibliography.md#white-lindsey-2023),
Eq. (13)); a sum over atoms is described by Qiu and White
([preprint](../../references/bibliography.md#qiu-white-2021), near Eq. (3)).
Differentiating $\operatorname{arsinh}$ gives
[`GCM-EQ-001`](../../formulation/gausslet/mapped-integrals.md#gcm-eq-001).
Since $\kappa\ge1/\ell$, $u$ increases strictly and is unbounded on both sides.

**GCM-TR-001.** *Derivatives.* Put $\varrho=\sqrt{(x-X_A)^2+c_A^2}$ and
$\cos\vartheta=(x-X_A)/\varrho$. The generating function of the Legendre
polynomials gives, for a real or complex shift $y$ with $|y|<\varrho$,
$((x+y-X_A)^2+c_A^2)^{-1/2}=\sum_m(-y)^m\varrho^{-m-1}P_m(\cos\vartheta)$. As
$|P_m|\le1$ on the real interval, the $m$-th derivative of each term is at most
$m!\varrho^{-m-1}$. A sum of powers of positive numbers is at most the power
of their sum. For $m\ge1$ therefore

<a id="gcm-eq-101"></a>
**Equation `GCM-EQ-101`**

$$
\left|\frac{\mathrm{d}^m\kappa}{\mathrm{d}x^m}\right|
\le\frac{m!}{\gamma}\sum_A\varrho_A^{-(m+1)}
\le m!\,\gamma^m\kappa(x)^{m+1}.
$$

No parameter of the geometry enters: any number of nuclei at any distances
gives the same bound. For $m=1$ it reads $|\kappa'|/\kappa^2\le\gamma$. The left
side is the absolute value of two derivatives of opposite sign: that of the spacing
$1/\kappa$ with respect to $x$ and that of $\ln\kappa$ with respect to $u$. For two points at distance $y$ in $x$, and
$v$ in $u$:

<a id="gcm-eq-102"></a>
**Equation `GCM-EQ-102`**

$$
\left|\frac{1}{\kappa(x+y)}-\frac{1}{\kappa(x)}\right|\le\gamma|y|,\qquad
e^{-\gamma|v|}\le\frac{\kappa(x(u+v))}{\kappa(x(u))}\le e^{\gamma|v|},\qquad
\frac1{\kappa}\le\ell .
$$

Neighboring sites thus differ in spacing by at most the factor $e^\gamma$. This
is the meaning of the strength, and the only smoothness parameter below.

**GCM-TR-002.** *Analytic continuation of the inverse.* Fix a real point $x$ and
set $q=\gamma\kappa(x)|y|$ for a complex shift $y$. By
[`GCM-EQ-101`](#gcm-eq-101) the Taylor series of $\kappa$ converges for $q<1$
and $|\kappa(x+y)-\kappa(x)|\le\kappa(x)q/(1-q)$. For $q<1/2$ the density has
no zero and $|1/\kappa(x+y)|\le\kappa(x)^{-1}(1-q)/(1-2q)$. Integrate
$\mathrm{d}x/\mathrm{d}u=1/\kappa$ from the real point $u$ along a straight
line of length $v$ in any complex direction. Then
$\mathrm{d}q/\mathrm{d}v\le\gamma(1-q)/(1-2q)$, which separates. The function
$\phi$ below increases only up to $q=1/2$, so the bound is stated for that range.
For $0\le q<1/2$:

<a id="gcm-eq-103"></a>
**Equation `GCM-EQ-103`**

$$
\begin{aligned}
\phi(q)&=2q+\ln(1-q),\qquad 0\le q<\tfrac12,\qquad \gamma|v|\le\phi(q)<1-\ln2\quad\Longrightarrow\\
|x(u+v)-x(u)|&\le\frac{q}{\gamma\kappa},\qquad
\left|\frac{1}{\kappa(x(u+v))}\right|\le\frac{1}{\kappa}\,\frac{1-q}{1-2q}.
\end{aligned}
$$

$\kappa$ without an argument is the value at $x(u)$. The inverse map is analytic
in the strip of half-width $(1-\ln2)/\gamma$ about the real axis, for every
geometry. One center and $\ell\to\infty$ gives $x=X+c\sinh(\gamma u)$ with the
first zero of $\kappa^{-1}$ at $\pi/(2\gamma)$. The general bound is thus smaller
than that case by a factor of about five.

*Continuation in $x$.* The same argument applied at every real $x$ shows that
$\kappa$ is analytic and has no zero for
$|\operatorname{Im}x|<1/(2\gamma\sup\kappa)$, where the supremum is over the
real axis and $\sup\kappa\le1/\ell+\sum_A1/(\gamma c_A)$. The disks about the
real points overlap, so $u(x)$ and the square root of $\kappa$ continue without
branches, and $|\operatorname{Im}u|<1/\gamma$ there. This strip is
sufficient and global. The larger disk about one point far from the nuclei says
nothing about the rest of the axis: the branch points at $X_A\pm\mathrm ic_A$ stay
near the nuclei.

## What the map preserves

Changing variables from $x$ to $u$ turns the overlap of
[`GCM-EQ-002`](../../formulation/gausslet/mapped-integrals.md#gcm-eq-002) into the
uniform overlap of [`GLT-EQ-003`](../../formulation/gausslet/gausslet.md#glt-eq-003):
the two square roots cancel the Jacobian. The metric is exact. Orthonormality
of a pair does not involve any other site, so it survives dropping sites.

*Infinite and stored sums.* The gausslet of G0 is the infinite sum
$G_0(u)=\sum_nd_ng_n(u)$ with exponentially decaying $d_n$
([`GLT-EQ-103`](gausslet.md#glt-eq-103)). At height $a$ the magnitude of each
Gaussian is its real value times $e^{a^2/(2s^2)}$. For $|\operatorname{Im}u|\le a$ the
series is therefore bounded by $e^{a^2/(2s^2)}$ times the sum of $|d_n|g_n(\operatorname{Re}u)$.
This sum converges locally uniformly and decays exponentially along the axis. So $G_0$ is entire, may be
differentiated term by term, and has exponential tails on every such strip.
A stored gausslet has finitely many rounded coefficients. It is entire too, but
its overlap is only close to the identity. For exact integrals of stored functions
the statements below hold with their **own** overlap in place of $\delta_{ij}$.

*Expansion.* For a square-integrable function $f$ of $x$ put $F(u)=f(x(u))/\sqrt{\kappa(x(u))}$.
Then $\int\chi_jf\,\mathrm{d}x=\int G_jF\,\mathrm{d}u$, and by the same change of
variables the squared defect is that of $F$ on the uniform line:

<a id="gcm-eq-104"></a>
**Equation `GCM-EQ-104`**

$$
\int_{\mathbb R}\left|f-\sum_j\chi_j\int\chi_jf\right|^2\mathrm{d}x
=\int_{\mathbb R}\left|F-\sum_jG_j\int G_jF\right|^2\mathrm{d}u .
$$

So the basis reproduces $\sqrt{\kappa}$ times a polynomial in $u$ as well as the
uniform line reproduces a polynomial, and not a polynomial in $x$. Polynomials
and constants are not square integrable. For them the statement is local: it
compares both sides on a bounded interval, as the
[uniform measurements](../../verification/gausslet.md#measured-quantities) of G0
do, and is a diagnostic, not a case of the equation. The error for $f$ is governed
by the derivatives of $F$ with respect to $u$. No general power of $\gamma$ for the
failure on polynomials in $x$ is derived here. A constant $f$ has $F=b$ with
$b=\kappa^{-1/2}$.

*Weights.* Let $\bar w$ be the weight of
[`GLT-EQ-004`](../../formulation/gausslet/gausslet.md#glt-eq-004) at unit spacing
and $E_j(F)=\int G_jF\,\mathrm{d}u-\bar wF(j)$ the uniform sampling defect.
Cauchy's estimate on the disk of [`GCM-EQ-103`](#gcm-eq-103) bounds every
derivative of $b$. With $b_j=b(j)$ and any $0<q<1/2$:

<a id="gcm-eq-105"></a>
**Equation `GCM-EQ-105`**

$$
\begin{aligned}
w_j&=\bar wb_j+E_j(b),\qquad
\int\chi_jf\,\mathrm{d}x=w_jf(x_j)+E_j(bf)-f(x_j)E_j(b),\\
\left|\frac{\mathrm{d}^mb}{\mathrm{d}u^m}\right|
&\le m!\left(\frac{\gamma}{\phi(q)}\right)^m\sqrt{\frac{1-q}{1-2q}}\;b(u).
\end{aligned}
$$

Insert the derivatives into [`GLT-EQ-106`](gausslet.md#glt-eq-106). The terms at the
site are $b_j$ times powers of $\gamma$ times the centered moments. The remainder
of order $M$ needs $b$ **between** the site and $j+t$, not $b_j$. By
[`GCM-EQ-102`](#gcm-eq-102) $b(j+t)\le b_je^{\gamma|t|/2}$, so the remainder relative
to $b_j$ contains $\int|G_0(t)||t|^Me^{\gamma|t|/2}\,\mathrm{d}t$. This must be
finite: $\gamma/2$ must be below the decay rate of $G_0$. Without that
condition use $b\le\sqrt\ell$, which gives the factor $\sqrt\ell/b_j$. With the
condition there is one **bound** of the relative weight defect for all sites. The defects
themselves differ from site to site. The weight stays signed;
nothing guarantees $w_j>0$ for large $\gamma$, so it is computed and tested.

## The diagonal rule on mapped functions

Let $f$ be the smooth partner in a density $\chi_jf$ and $\varphi$ a smooth
potential. The rule [`GIN-EQ-005`](../../formulation/gausslet/mapped-integrals.md#gin-eq-005)
replaces $\int\chi_jf\varphi$ by
$(\int\chi_jf)(\int\chi_j\varphi)/w_j$: expanding $f$ in the basis and replacing
each product keeps only the diagonal term.

**GCM-TR-003.** With $f_j=f(x_j)$, $\varphi_j=\varphi(x_j)$ and
$E_0=E_j(b)$, $E_1=E_j(bf\varphi)$, $E_2=E_j(bf)$, $E_3=E_j(b\varphi)$,
the second identity of [`GCM-EQ-105`](#gcm-eq-105) gives the three integrals.
All point products cancel:

<a id="gcm-eq-106"></a>
**Equation `GCM-EQ-106`**

$$
\begin{aligned}
\int\chi_jf\varphi\,\mathrm{d}x-\frac{1}{w_j}\int\chi_jf\,\mathrm{d}x\int\chi_j\varphi\,\mathrm{d}x
&=E_1-f_jE_3-\varphi_jE_2+f_j\varphi_jE_0\\
&\quad-\frac{(E_2-f_jE_0)(E_3-\varphi_jE_0)}{w_j}.
\end{aligned}
$$

For a uniform map $E_0=0$ up to the constant $b$, and the identity is
[`GLT-EQ-107`](gausslet.md#glt-eq-107). The first line is $E_j$ of
$b(f-f_j)(\varphi-\varphi_j)$: the defect is a sampling defect of a product that
vanishes at the site to second order. If either factor is constant it is zero;
a constant potential shows that the charge is exact. Reading $\chi_jf$ as a sum of
products of basis functions assumes that $f$ lies in the span. The identity
concerns **one** leg with smooth partners. It is neither the error of the
two-electron integral nor a bound for the energy of a density near a cusp.

<a id="both-legs"></a>
*Both legs.* Let $B(p,q)$ be the interaction of two pair densities with the same
kernel throughout, $p'$ and $q'$ their replacements, $\delta p=p-p'$ and
$\delta q=q-q'$. By bilinearity the error of the rule is
$B(p,q)-B(p',q')=\delta B$ with $\delta B=B(\delta p,q)+B(p',\delta q)$. Expanded about the
unreplaced densities it is $B(\delta p,q)+B(p,\delta q)-B(\delta p,\delta q)$; the
last term must not be forgotten. $\delta p$ has no charge but is not small near
a cusp. For orbitals $f$ and $g$ the pairs are $f^{\ast}f$ and $g^{\ast}g$ in the
Coulomb energy and the transition densities $f^{\ast}g$ and $g^{\ast}f$ in the exchange energy. The
diagonal error at fixed orbitals is the sum of these terms, with $f$ and $g$ the
**same computed orbitals** in both interactions. A change of the kernel is a separate
error. When each interaction has its own self-consistent orbitals, the
difference of the two minima also contains the relaxation. G2 and G3 must measure these errors.

## Energy error of a kept space

<a id="gcm-as-002"></a>
**GCM-AS-002.** $H$ is a self-adjoint operator bounded from below with lowest
eigenvalue $E$ and normalized eigenfunction $f$. $\Pi$ is the orthogonal projector on
the kept span and $\Pi f\ne0$ lies in the form domain.

**GCM-TR-004.** Let $g=(1-\Pi)f$. Because $(H-E)f=0$, replacing $\Pi f$ by $f-g$ in
$\langle\Pi f|H-E|\Pi f\rangle$ leaves $\langle g|H-E|g\rangle$. Divide by
$\langle\Pi f|\Pi f\rangle=1-\langle g|g\rangle$ and use the variational principle:

<a id="gcm-eq-107"></a>
**Equation `GCM-EQ-107`**

$$
0\le E_{\rm kept}-E\le\frac{\langle g|H-E|g\rangle}{1-\langle g|g\rangle},
\qquad g=(1-\Pi)f .
$$

It covers resolution and box together. Sites dropped by
[`GCM-EQ-004`](../../formulation/gausslet/mapped-integrals.md#gcm-eq-004) add only
the components of $f$ on them. Such a component is an integral over the whole
mapped function. It is controlled by the decay of $f$ **or** by the tail of the
basis function, whichever is slower, and the quadratic form also contains cross
terms between resolution and box. A pure law $e^{-2\beta B}$ for a function decaying
as $e^{-\beta r}$ is thus an expectation, not a consequence. The equation is a
bound of the complete quadratic form for full, exact one-electron matrices; it does
not hold after the diagonal rule.

At a fixed map, adding sites nests the spaces, so the lowest eigenvalue of the same
exact operator does not increase. It need not decrease strictly, and at
fixed spacing it converges to the value of that map's complete set of sites, not to
$E$. Approximate matrices, a Gaussian sum in place of the potential and rounding
follow this order only up to their own errors. Spaces of different maps are not nested.

*Cusp.* The momentum density of the 1s function of nuclear charge $Z$ is
$64\pi Z^5/(k^2+Z^2)^4$ with measure $\mathrm{d}\mathbf k/(2\pi)^3$. Suppose a
grid of spacing $\delta$ at the nucleus represents momenta below $\pi/\delta$
and no others, with $\pi/\delta\gg Z$. The kinetic part dominates
[`GCM-EQ-107`](#gcm-eq-107) there, and

<a id="gcm-eq-108"></a>
**Equation `GCM-EQ-108`**

$$
\Delta E_{\rm cusp}\approx\frac{1}{(2\pi)^3}\int_{k>\pi/\delta}\frac{k^2}{2}\,\frac{64\pi Z^5}{k^8}\,\mathrm{d}\mathbf k
=\frac{16}{3\pi^4}\,Z^2(Z\delta)^3 .
$$

This is a **scale**, not a bound: the sphere and the sharp cutoff are models.
It suggests a third-power law in $Z\delta$ and a factor $Z^2$, with a coefficient
to be measured for each bank, map and range of $\delta$. A higher polynomial order of the bank does not
improve the power, because the cusp is not smooth.

## One-dimensional integrals

From $\chi_j=\sqrt\kappa G_j(u(x))$ and $\mathrm{d}u=\kappa\,\mathrm{d}x$:

<a id="gin-eq-101"></a>
**Equation `GIN-EQ-101`**

$$
\chi_j'(x)=\kappa^{3/2}G_j'(u)+\frac{\kappa'}{2\sqrt\kappa}G_j(u).
$$

Multiplying two of these and dividing by $\kappa$ gives
[`GIN-EQ-002`](../../formulation/gausslet/mapped-integrals.md#gin-eq-002).

**GIN-TR-001.** The mixed term there is $\kappa'/4$ times the
derivative of $G_iG_j$ with respect to $u$. Integrate it by parts, using
$\mathrm{d}\kappa'/\mathrm{d}u=\kappa''/\kappa$; the boundary terms vanish
because the gausslets decay exponentially and $\kappa'$ is bounded:

<a id="gin-eq-102"></a>
**Equation `GIN-EQ-102`**

$$
T_{ij}=\frac12\int_{\mathbb R}\left[\kappa^2G_i'G_j'
+\left(\frac{\kappa'^2}{4\kappa^2}-\frac{\kappa''}{2\kappa}\right)G_iG_j\right]\mathrm{d}u .
$$

By [`GCM-EQ-101`](#gcm-eq-101) the magnitude of the round bracket is at most
$\frac54\gamma^2\kappa^2$. The second form uses other derivatives than the first
and serves as its check.

### Equal steps in the reference coordinate

<a id="gin-as-001"></a>
**GIN-AS-001.** $f$ is analytic for $|\operatorname{Im}u|<v_0$. For every
$0<a<v_0$ it tends to zero at both real ends uniformly for
$|\operatorname{Im}u|\le a$, and $N(a)$ is a finite upper bound of
$\int|f(u\pm\mathrm ia)|\,\mathrm{d}u$.

Moving the line of integration to height $a$ bounds the Fourier transform of $f$ at
frequency $k$ by $N(a)e^{-|k|a}$. Poisson summation writes the error of the
sum with step $\eta$ as the sum of the transform over the nonzero multiples of
$2\pi/\eta$; for a shifted lattice each term only gains a phase. Hence for every
$0<a<v_0$

<a id="gin-eq-103"></a>
**Equation `GIN-EQ-103`**

$$
\left|\eta\sum_{p\in\mathbb Z}f(p\eta)-\int_{\mathbb R}f(u)\,\mathrm{d}u\right|
\le\frac{2N(a)}{e^{2\pi a/\eta}-1}.
$$

All integrands of the normative section, written in $u$, satisfy the assumption
with $v_0=(1-\ln2)/\gamma$ by [`GCM-EQ-103`](#gcm-eq-103): for finite $\ell$ the
factors with $\kappa$ are bounded on each smaller strip, powers of $x$ grow like
powers of $u$, a Gaussian factor has magnitude at most $e^{\zeta(\operatorname{Im}x)^2}$,
and the gausslets decay exponentially. The equation is a **bound**. $N(a)$ grows
with the height, for the gausslets like $e^{a^2/s^2}$ and for a sharp factor like
$e^{\zeta(\operatorname{Im}x)^2}$, and is large when it is computed from absolute amplitudes. The
bound shows that the sum converges faster than any power of $\eta$. It does not
say that the error itself follows a law from one step to the next.
Production therefore estimates the error, and the checker tests the estimate.

*Even and odd nodes.* Let $E$ and $O$ be the sums over the even and the odd nodes
of the lattice, each with the weight $2\eta$ of a complete rule of double step.
Then $(E+O)/2$ is the sum with step $\eta$. By the phases of the shifted lattice
$(E-O)/2$ is the sum of the transform over the **odd** multiples of $\pi/\eta$, while the
error of the fine sum comes from the even ones. The square of a
relative difference $D$ estimates the fine error when a Gaussian law with one
dominant frequency holds, because doubling the frequency then more than doubles the
exponent. It is a heuristic. A narrow Gaussian centered half a fine step from a
node has $E=O$ by reflection and still a wrong fine sum.

### Two rules for a Gaussian factor

Put $\sigma=\kappa(A)/\sqrt{2\zeta}$: the width of the Gaussian factor in units
of sites. Two integrals need such rules: $I_{ij}$ and the inner integral of the pair
factors, $J_k(\zeta,A)=\int\chi_k(x)e^{-\zeta(x-A)^2}\,\mathrm{d}x$. Rule U takes equal
steps $\eta$ in $u$. With $\mathrm{d}x=\mathrm{d}u/\kappa$ the integrand is
$G_iG_je^{-\zeta(x(u)-A)^2}$ for $I$ and $\kappa^{-1/2}G_ke^{-\zeta(x(u)-A)^2}$ for $J$.
Rule V substitutes $x=A+v/\sqrt\zeta$ and takes equal steps $h_v$ in $v$. The integrand
is then $\zeta^{-1/2}e^{-v^2}$ times $\kappa G_iG_j$ for $I$ and times $\kappa^{1/2}G_k$
for $J$, with $\kappa$ and $u$ taken at $x$.

*Strips.* Rule U has the strip of [`GCM-EQ-103`](#gcm-eq-103). For rule V the
continuation in $x$ above gives the sufficient global half-width
$\sqrt\zeta/(2\gamma\sup\kappa)$ in $v$, and [`GIN-EQ-103`](#gin-eq-103) holds with it.
For a center far from the nuclei this can be much smaller than the disk about the
center suggests. The small real factor $e^{-v^2}$ at a distant branch point makes its
effect plausible to neglect, but moving a contour through the branch is not justified by
that. There the rule is only an estimated one.

**GIN-TR-002.** *Leading law.* Suppose that the map is affine over the relevant
range. At height $a$ one gausslet then grows as $e^{a^2/(2s^2)}$ in rule U and the factor
as $e^{a^2/(2\sigma^2)}$. In rule V the factor grows as $e^{a^2}$ and one gausslet as
$e^{\sigma^2a^2/s^2}$, because $u$ moves by $\sqrt2\sigma a$. $I$ has two gausslets. If the
growth is $e^{\alpha a^2}$, the exponent $\alpha a^2-2\pi a/\eta$ is smallest at
$a=\pi/(\alpha\eta)$. The leading exponents for $I$ are

<a id="gin-eq-104"></a>
**Equation `GIN-EQ-104`**

$$
\ln\mathrm{err}_{\rm U}\approx-\frac{(\pi/\eta)^2}{s^{-2}+(2\sigma^2)^{-1}},\qquad
\ln\mathrm{err}_{\rm V}\approx-\frac{(\pi/h_v)^2}{1+2\sigma^2s^{-2}}.
$$

For $J$, with one gausslet, replace $s^{-2}$ by $1/(2s^2)$ in both denominators. These
are model laws for the affine map, valid while the optimal height lies inside the
strip; otherwise the exponent is $\alpha v_0^2-2\pi v_0/\eta$, linear in $1/\eta$. They are
not bounds and leave out all factors in front. Rule U fails for $\sigma\to0$ and
rule V for large $\sigma$, where it also leaves the region in which the map is
affine. In the model both are good around $\sigma=1/5$, where the choice is made. The law
selects the first steps. The accepted steps follow from the checks in the
[design](../../design/gausslet-integrals.md#error-control).

*Finite windows.* Both rules cut infinite sums, and no step refinement sees the omitted
part. In rule U the omitted nodes are bounded by absolute amplitudes times the growth of the
remaining factors. In rule V the omitted nodes $|n|>n_v$ of a constant amplitude lose the
fraction $(2h_v/\sqrt\pi)\sum_{n>n_v}e^{-(nh_v)^2}$. The amplitude $\kappa G_iG_j$ may
grow away from the center, so its supremum over the omitted range belongs in the
bound. The square integral of a tail, a measure of locality, does not control a
tail that enters linearly, as in $w$ and in $P$ for broad Gaussians.

### Pair factors

Integrate over $x'$ first, with $J_k$ as above. Then

<a id="gin-eq-105"></a>
**Equation `GIN-EQ-105`**

$$
P_{ik}(\zeta)=\int_{\mathbb R}\frac{G_i(u)}{\sqrt\kappa}\,J_k(\zeta,x(u))\,\mathrm{d}u
\approx\eta\sum_p\frac{G_i(u_p)}{\sqrt{\kappa(x_p)}}\,J_k(\zeta,x_p),\qquad
u_p=p\eta,\quad x_p=x(u_p).
$$

$J_k$ is $\chi_k$ smoothed by a Gaussian in $x$. This makes it plausible that the
outer sum needs a step like that of an overlap, but does not prove it: the outer step is
in $u$, and the inner values are themselves approximate. The outer step is therefore
refined on its own, with the inner rule held fixed. The inner
integral has the center $x_p$ and uses rule U or V
according to $\sigma_p=\kappa(x_p)/\sqrt{2\zeta}$ **at that center**. A rule chosen
once per $\zeta$ at the nucleus would be wrong far out, where the sites are
wide.

*Inner errors.* If the inner value at node $p$ is wrong by $\epsilon_p$, the outer sum changes by at most
$\eta\sum_p|G_i(u_p)|\kappa(x_p)^{-1/2}|\epsilon_p|$, thus by the absolute outer weight
sum times the largest $|\epsilon_p|$. This includes the jump between rules at
neighboring nodes, which is not smooth in $p$ and which the outer rule cannot
average away. The computed matrix is symmetric only up to the quadrature
error, a free check, but a symmetric matrix can still be wrong. It is
symmetrized after the check.

*Sharp limit.* The Gaussian of [`GIN-EQ-004`](../../formulation/gausslet/mapped-integrals.md#gin-eq-004)
is $\sqrt{\pi/\zeta}$ times the heat kernel at time $1/(4\zeta)$. In
Fourier space expand $e^{-k^2/(4\zeta)}$; for a nonnegative argument the
remainder after three terms is at most the fourth term. Three integrations by
parts and the Schwarz inequality give

<a id="gin-eq-106"></a>
**Equation `GIN-EQ-106`**

$$
\begin{aligned}
P_{ik}(\zeta)&=\sqrt{\frac{\pi}{\zeta}}\left[\delta_{ik}-\frac{1}{4\zeta}\int\chi_i'\chi_k'\,\mathrm{d}x
+\frac{1}{32\zeta^2}\int\chi_i''\chi_k''\,\mathrm{d}x+\Delta_{ik}\right],\\
|\Delta_{ik}|&\le\frac{1}{384\zeta^3}\left(\int\chi_i'''^2\,\mathrm{d}x\int\chi_k'''^2\,\mathrm{d}x\right)^{1/2}.
\end{aligned}
$$

The leading term is the overlap, the identity for the infinite sums. For
exactly integrated stored functions their own overlap stands there. A very sharp
Gaussian contributes to the interaction like a point contact. The first correction is $-T_{ik}/(2\zeta)$.
Production uses [`GIN-EQ-105`](#gin-eq-105) at all $\zeta$ and this series only as
an independent check.

## The Coulomb sum

Substitute $\tau=e^y$ in the Gaussian integral over $\tau$ from zero to
infinity:

<a id="cgs-eq-101"></a>
**Equation `CGS-EQ-101`**

$$
\frac1r=\frac{2}{\sqrt\pi}\int_0^\infty e^{-r^2\tau^2}\,\mathrm{d}\tau
=\frac{2}{\sqrt\pi}\int_{\mathbb R}e^{y-r^2e^{2y}}\,\mathrm{d}y\qquad(r>0).
$$

Equal steps $h$ in $y$ give the nodes and weights of
[`CGS-EQ-001`](../../formulation/gausslet/mapped-integrals.md#cgs-eq-001). This is
the substitution Beylkin and Monzón use for power functions
([2010](../../references/bibliography.md#beylkin-monzon-2010), Theorems 3 and 5).
Their Theorem 3, Eq. (16), already gives a relative error of the infinite sum that is
uniform for all $r>0$. Ours are the specialization to $1/r$ with an explicit
constant, the single merged term for the small nodes and its error at every
distance.

**CGS-TR-001.** *Alias error.* The Fourier transform of the complete integrand,
the factor $2/\sqrt\pi$ included, at frequency $k$ with kernel $e^{-\mathrm iky}$ is
$\pi^{-1/2}r^{-1+\mathrm ik}\Gamma(\frac12-\frac{\mathrm ik}{2})$, by the
substitution $r^2e^{2y}$. At $k=0$ it is $1/r$. Its magnitude follows from
$|\Gamma(\frac12+\mathrm it)|^2=\pi/\cosh(\pi t)$. The dependence on $r$ is the
factor $1/r$ and a phase. Poisson summation over $k=2\pi m/h$, $m\ne0$, and
$\cosh t\ge\frac12e^t$ give for the infinite sum

<a id="cgs-eq-102"></a>
**Equation `CGS-EQ-102`**

$$
\left|r\sum_{q\in\mathbb Z}\omega_qe^{-\zeta_qr^2}-1\right|
\le2\sum_{m\ge1}\frac{1}{\sqrt{\cosh(\pi^2m/h)}}
\le\frac{2\sqrt2}{e^{\pi^2/(2h)}-1}=\varepsilon_a\qquad(r>0).
$$

The **bound** is the same at all distances. The relative error itself oscillates with
$\ln r$, because of the phases, and changes sign. The step for a wanted
$\varepsilon_a$ is $h=\pi^2/[2\ln(1+2\sqrt2/\varepsilon_a)]$.

**CGS-TR-002.** *Small nodes.* The omitted nodes $q<q_-$ are a geometric series:
the sum of $\omega_q\tau_q^{2n}$ over them is
$\frac{2h}{\sqrt\pi}\tau_{q_-}^{2n+1}/(e^{(2n+1)h}-1)$. The merged term has their
total weight ($n=0$) and their mean exponent ($n=1$ over $n=0$). The function
$e^{-r^2\zeta}$ of $\zeta$ is convex, with second derivative between zero and $r^4$. By
Jensen's inequality and the second-order remainder about the mean, the
difference is at most $\frac12r^4$ times the variance, hence at most the second
moment ($n=2$):

<a id="cgs-eq-103"></a>
**Equation `CGS-EQ-103`**

$$
0\le\sum_{q<q_-}\omega_qe^{-\zeta_qr^2}-\omega_{\ast}e^{-\zeta_{\ast}r^2}
\le\min\left(\omega_{\ast},\ \frac{hr^4}{\sqrt\pi}\frac{\tau_{q_-}^5}{e^{5h}-1}\right).
$$

**CGS-TR-003.** *Large nodes.* The integrand of [`CGS-EQ-101`](#cgs-eq-101)
decreases in $y$ once $2r^2\tau^2\ge1$. Then the sum over the omitted nodes is
below the integral from the last kept node:

<a id="cgs-eq-104"></a>
**Equation `CGS-EQ-104`**

$$
0\le r\sum_{q>q_+}\omega_qe^{-\zeta_qr^2}\le\operatorname{erfc}(r\tau_+)
\qquad\left(r\ge\frac{1}{\sqrt2\,\tau_+}\right).
$$

Adding the three errors with their signs gives
[`CGS-EQ-002`](../../formulation/gausslet/mapped-integrals.md#cgs-eq-002). At
smaller $r$ the kernel error is as large as the kernel. The omitted large nodes
alone are integrable: integrate each Gaussian over the whole space, small and large
$r$ together, and sum the geometric series, with $2h\le e^{2h}-1$:

<a id="cgs-eq-105"></a>
**Equation `CGS-EQ-105`**

$$
\int_{\mathbb R^3}\sum_{q>q_+}\omega_qe^{-\zeta_qr^2}\,\mathrm{d}\mathbf r
=\frac{2\pi h}{\tau_+^2\,(e^{2h}-1)}\le\frac{\pi}{\tau_+^2}.
$$

This is the integral of the large-node part only, not of the total error of the sum.
The alias error and the merged term come in addition.

**CGS-TR-004.** *Energies.* Let $\rho\ge0$ be a density with $N$ electrons, in a
domain where all distances are at most $R_{\max}$. The relative errors act on
positive integrands. The large-node error is a positive convolution kernel of
the integral above: at a nucleus take the maximum of $\rho$. For two
densities translate one against the other; by the Schwarz inequality
$\int\rho(\mathbf r)\rho(\mathbf r-\mathbf d)\,\mathrm{d}\mathbf r\le\int\rho^2\,\mathrm{d}\mathbf r$
for every $\mathbf d$. With the nuclear attraction energy
$-E_{\rm ne}$, $E_{\rm ne}>0$, and the Hartree energy $E_{\rm J}$, one half of the
double integral:

<a id="cgs-eq-106"></a>
**Equation `CGS-EQ-106`**

$$
\begin{aligned}
|\Delta E_{\rm ne}|&\le(\varepsilon_a+\varepsilon_l)E_{\rm ne}+\frac{\pi}{\tau_+^2}\sum_AZ_A\max\rho,\\
|\Delta E_{\rm J}|&\le(\varepsilon_a+\varepsilon_l)E_{\rm J}+\frac{\pi}{2\tau_+^2}\int\rho^2\,\mathrm{d}\mathbf r .
\end{aligned}
$$

*Exchange.* The one-particle density matrix obeys
$|\rho(\mathbf r,\mathbf r')|^2\le\rho(\mathbf r)\rho(\mathbf r')$ at every pair of points. With the
**absolute** kernel error the same lines therefore bound the error of
$\frac12\iint|\rho(\mathbf r,\mathbf r')|^2/|\mathbf r-\mathbf r'|$, with this integral in the relative term, and so of the
smaller exchange energy of a closed shell. Positivity of an error operator is
not used, since the alias error has no sign.

*Outside the domain.* For distances above $R_{\max}$ the relative bound of the merged
term is replaced by $\omega_{\ast}$ ([`CGS-EQ-103`](#cgs-eq-103)). This adds
$\omega_{\ast}Z_A$ times the electron charge farther than $R_{\max}$ from nucleus $A$, and
$\omega_{\ast}/2$ times the integral of $\rho(\mathbf r)\rho(\mathbf r')$ over all pairs farther
apart than $R_{\max}$. These masses are to be estimated, not assumed to be zero.

*Signed densities.* After the diagonal rule the density is a sum of signed functions
$\chi_{\mathbf i}/w_{\mathbf i}$, and in exchange it is a transition density. The
estimates above then need the **absolute** densities. Their integrals can exceed the
charge, and conservation of the charge does not bound them. Alternatively refine the sum on
the actual contractions. Division by small weights can amplify an error.

*The 1s shell.* For one normalized hydrogenic 1s function of a nucleus $Z$ the mean of
$1/r$ is $Z$ and the attraction to the charge $Z$ has the magnitude $Z^2$. The bare
self-repulsion integral is $\frac58Z$ and its Hartree energy, with the factor one half,
$\frac5{16}Z$. For a doubly occupied shell $\max\rho=2Z^3/\pi$, so the large nodes
contribute at most $2Z^4/\tau_+^2$ to the attraction. This is the value of one model shell. For a molecule use the maximum of
its own density.
