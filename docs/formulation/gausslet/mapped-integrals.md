# Mapped gausslets, one-dimensional integrals and the Coulomb sum

G1 specification, 2026-12-24 (reviewed 2026-12-24; accepted by the owner with G1 on 2026-12-26).
It continues the [uniform line](gausslet.md) of G0. See
[notation](../notation.md#mapped-gausslet-notation),
[notes and sources](../../notes/gausslet/g1-mapped-integrals-notes.md),
[derivation](../../derivations/gausslet/mapped-integrals.md),
[design](../../design/gausslet-integrals.md) and
[verification](../../verification/gausslet-integrals.md).
Everything here is one-dimensional except the radial sum and the rule
[`GIN-EQ-005`](#gin-eq-005), which states what the one-dimensional factors are
for. The three-dimensional basis and Hamiltonian belong to G2.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`GCM-EQ-001`](#gcm-eq-001) | Density of sites and coordinate map | [`GCM-EQ-001`](#gcm-eq-001) |
| [`GCM-EQ-002`](#gcm-eq-002) | Mapped basis and its exact metric | [`GCM-EQ-002`](#gcm-eq-002) |
| [`GCM-EQ-003`](#gcm-eq-003) | Two nuclei on sites | [`GCM-EQ-003`](#gcm-eq-003) |
| [`GCM-EQ-004`](#gcm-eq-004) | Kept sites of a finite domain | [`GCM-EQ-004`](#gcm-eq-004) |
| [`GIN-EQ-001`](#gin-eq-001) | Signed weights and position powers | [`GIN-EQ-001`](#gin-eq-001) |
| [`GIN-EQ-002`](#gin-eq-002) | Kinetic energy | [`GIN-EQ-002`](#gin-eq-002) |
| [`GIN-EQ-003`](#gin-eq-003) | Gaussian factor | [`GIN-EQ-003`](#gin-eq-003) |
| [`GIN-EQ-004`](#gin-eq-004) | Pair factor | [`GIN-EQ-004`](#gin-eq-004) |
| [`GIN-EQ-005`](#gin-eq-005) | Integral diagonal approximation | [`GIN-EQ-005`](#gin-eq-005) |
| [`CGS-EQ-001`](#cgs-eq-001) | Gaussian sum for the Coulomb kernel | [`CGS-EQ-001`](#cgs-eq-001) |
| [`CGS-EQ-002`](#cgs-eq-002) | Pointwise error of the sum | [`CGS-EQ-002`](#cgs-eq-002) |

## Coordinate map

Let nuclei have the distinct coordinates $X_A$ on the axis. The parameters are
the strength $\gamma>0$ (dimensionless), one core size $c_A>0$ per nucleus and
the outer spacing $\ell>0$, both in bohr, and a real offset $u_0$. All are
finite. The density of sites is $\kappa$ and the reference coordinate is $u$:

<a id="gcm-eq-001"></a>
**Equation `GCM-EQ-001`**

$$
\begin{aligned}
\kappa(x)&=\frac1\ell+\frac1\gamma\sum_A\frac{1}{\sqrt{(x-X_A)^2+c_A^2}},\\
u(x)&=\frac{x}{\ell}+\frac1\gamma\sum_A\operatorname{arsinh}\frac{x-X_A}{c_A}-u_0,
\qquad \frac{\mathrm{d}u}{\mathrm{d}x}=\kappa(x)>0 .
\end{aligned}
$$

$u$ maps the real line onto itself, so the inverse $x(u)$ exists and is
unique. $1/\kappa$ is the local spacing in bohr. At a nucleus it is at most
$\gamma c_A$, and other nuclei only make it smaller. It grows with distance at a
rate of at most $\gamma$ and never exceeds $\ell$
([`GCM-EQ-102`](../../derivations/gausslet/mapped-integrals.md#gcm-eq-102)).
Without nuclei the map is a uniform grid.

An axis perpendicular to a line of nuclei has one center. Its core size is the
smallest of the $c_A$. Coordinates $X_A$ and the offset may have any sign.
Projected centers that coincide must be merged before the map is built.

## Mapped basis

Let $G_j$ be the uniform gausslet of
[`GLT-EQ-003`](gausslet.md#glt-eq-003) at unit spacing, as a function of the
dimensionless reference coordinate. It is the **infinite** Gaussian sum. A
stored function has finitely many terms, with the defects bounded in G0.

<a id="gcm-eq-002"></a>
**Equation `GCM-EQ-002`**

$$
\chi_j(x)=\sqrt{\kappa(x)}\,G_j(u(x)),\qquad
\int_{\mathbb R}\chi_i^{\ast}(x)\chi_j(x)\,\mathrm{d}x=\delta_{ij},\qquad
x_j=x(j).
$$

The metric is exact for every admissible map and for every subset of sites. This
holds for the infinite sums. The overlap of stored functions differs
from the identity, by the G0 metric defect and by the quadrature. It must be
measured and never replaced by the identity as evidence.
The functions have units $\mathrm{bohr}^{-1/2}$ and are real. $x_j$ is the
site. Three properties of the uniform line do **not** carry over exactly:
polynomials in $x$ are no longer reproduced to the uniform accuracy, a site
does not act as a point for smooth functions to that accuracy, and the weights
are not known in closed form. The derived defects are
[`GCM-EQ-104`](../../derivations/gausslet/mapped-integrals.md#gcm-eq-104),
[`GCM-EQ-105`](../../derivations/gausslet/mapped-integrals.md#gcm-eq-105) and
[`GCM-EQ-106`](../../derivations/gausslet/mapped-integrals.md#gcm-eq-106).

**Nuclei on sites.** The error of a nuclear cusp depends on where the nucleus
lies between sites. In a few
[probes](../../notes/gausslet/g1-mapped-integrals-notes.md#nucleus-position)
it was smallest on a site; this is an observation, not a theorem. The offset
$u_0$ puts the first nucleus on site zero. Let $\gamma_0$ be the requested
strength. The core sizes are chosen first, for example $c_A=\gamma_0/Z_A$, and
then **held fixed**. For two nuclei at distance $R$ the strength of the axis
through them is lowered to the nearest value that puts the second one on a site
too, on site $n$, or $-n$ if it lies to the left of the first:

<a id="gcm-eq-003"></a>
**Equation `GCM-EQ-003`**

$$
\Lambda=\operatorname{arsinh}\frac{R}{c_1}+\operatorname{arsinh}\frac{R}{c_2},\qquad
n=\left\lceil\frac{R}{\ell}+\frac{\Lambda}{\gamma_0}\right\rceil,\qquad
\gamma=\frac{\Lambda}{n-R/\ell}\le\gamma_0 .
$$

Transverse axes keep $\gamma_0$. Recomputing the $c_A$ from the lowered $\gamma$
would move the second nucleus off its site again. For more than two nuclei only
the first is aligned; the position of each of the others relative to its nearest
site is reported.

**Finite domain.** For a box margin $B>0$ keep

<a id="gcm-eq-004"></a>
**Equation `GCM-EQ-004`**

$$
\mathcal J=\{j\in\mathbb Z:\ \min_A X_A-B\le x_j\le\max_A X_A+B\}.
$$

In terms of $u$ these are the integers from the ceiling of $u$ at the lower end
to the floor of $u$ at the upper end, both ends included. Without centers the
two ends must be given directly. The ceilings and floors here and in
[`GCM-EQ-003`](#gcm-eq-003) are exact statements. What a computed value within its error of
an integer means is a numerical convention, fixed in the
[design](../../design/gausslet-integrals.md#integer-decisions).

Functions are dropped, never cut off or orthogonalized again. All integrals
stay integrals over the whole line. The energy error is bounded by the
discarded part of the exact function
([`GCM-EQ-107`](../../derivations/gausslet/mapped-integrals.md#gcm-eq-107)).

## One-dimensional integrals

Here $\ell$ is finite, $m\ge0$ is an integer, $\zeta>0$ a Gaussian exponent in
$\mathrm{bohr}^{-2}$, and $A$ a real center. $G_i,G_j$ and their derivatives
$G_i',G_j'$ are taken at $u$, and $\kappa,\kappa'$ at $x(u)$, where the prime on
$\kappa$ is the derivative with respect to $x$.

<a id="gin-eq-001"></a>
**Equation `GIN-EQ-001`**

$$
w_j=\int_{\mathbb R}\chi_j(x)\,\mathrm{d}x
=\int_{\mathbb R}\frac{G_j(u)}{\sqrt{\kappa}}\,\mathrm{d}u,\qquad
Q^{(m)}_{ij}=\int_{\mathbb R}\chi_i(x)x^m\chi_j(x)\,\mathrm{d}x
=\int_{\mathbb R}G_iG_j\,x(u)^m\,\mathrm{d}u .
$$

<a id="gin-eq-002"></a>
**Equation `GIN-EQ-002`**

$$
T_{ij}=\frac12\int_{\mathbb R}\chi_i'(x)\chi_j'(x)\,\mathrm{d}x
=\frac12\int_{\mathbb R}\left[\kappa^2G_i'G_j'+\frac{\kappa'}{2}\left(G_iG_j'+G_i'G_j\right)
+\frac{\kappa'^2}{4\kappa^2}G_iG_j\right]\mathrm{d}u .
$$

<a id="gin-eq-003"></a>
**Equation `GIN-EQ-003`**

$$
I_{ij}(\zeta,A)=\int_{\mathbb R}\chi_i(x)\,e^{-\zeta(x-A)^2}\chi_j(x)\,\mathrm{d}x
=\int_{\mathbb R}G_iG_j\,e^{-\zeta(x(u)-A)^2}\,\mathrm{d}u .
$$

<a id="gin-eq-004"></a>
**Equation `GIN-EQ-004`**

$$
P_{ij}(\zeta)=\iint_{\mathbb R^2}\chi_i(x)\,e^{-\zeta(x-x')^2}\chi_j(x')\,\mathrm{d}x\,\mathrm{d}x' .
$$

All four matrices are real and symmetric. $T$, $I$ and $P$ are positive
semidefinite. The one-body operators of G2 use $T$, $Q$ and $I$ as full
matrices. $P$ is used only by the interaction.

## What the integral diagonal approximation replaces

Write $\mathbf i=(i_x,i_y,i_z)$ for a product function
$\chi_{\mathbf i}$ and $w_{\mathbf i}$ for the product of its weights, none of
which may vanish. In a two-electron integral each product of two basis
functions is replaced by a single function of the same charge:

<a id="gin-eq-005"></a>
**Equation `GIN-EQ-005`**

$$
\begin{aligned}
\chi_{\mathbf i}\chi_{\mathbf j}&\ \longrightarrow\ \delta_{\mathbf i\mathbf j}\,\frac{\chi_{\mathbf i}}{w_{\mathbf i}},\qquad
(\mathbf i\mathbf j|\mathbf k\mathbf l)\ \longrightarrow\ \delta_{\mathbf i\mathbf j}\delta_{\mathbf k\mathbf l}\mathcal V_{\mathbf i\mathbf k},\\
\mathcal V_{\mathbf i\mathbf k}&=\frac{1}{w_{\mathbf i}w_{\mathbf k}}\sum_{q}\omega_q
\prod_{\nu=x,y,z}P^{(\nu)}_{i_\nu k_\nu}(\zeta_q).
\end{aligned}
$$

The sum is that of [`CGS-EQ-001`](#cgs-eq-001). The replacement keeps the number
of electrons exactly and keeps $\mathcal V$ positive semidefinite. It is an
approximation of the interaction, not a quadrature error: it does not vanish
when all integrals are exact, and the energy is no longer an upper bound. Its
energy error is the difference of the interaction energies of the **same**
orbitals with and without the replacement, on both legs, exchange included
([derivation](../../derivations/gausslet/mapped-integrals.md#both-legs)). It is
charged to its own share of the energy budget. The identity
[`GCM-EQ-106`](../../derivations/gausslet/mapped-integrals.md#gcm-eq-106)
describes one leg with a smooth partner and is no energy bound. The nuclear attraction, the
kinetic energy and all powers are never replaced.

## Gaussian sum for the Coulomb kernel

Choose a distance $R_{\max}>0$, a step $h>0$ and integers $q_-<q_+$, and set $\tau_q=e^{qh}$ in
$\mathrm{bohr}^{-1}$. One merged term $q=\ast$ stands for all $q<q_-$:

<a id="cgs-eq-001"></a>
**Equation `CGS-EQ-001`**

$$
\begin{aligned}
S(r)&=\omega_{\ast}e^{-\zeta_{\ast}r^2}+\sum_{q=q_-}^{q_+}\omega_qe^{-\zeta_qr^2},
&\omega_q&=\frac{2h}{\sqrt\pi}\tau_q,&\zeta_q&=\tau_q^2,\\
&&\omega_{\ast}&=\frac{2h}{\sqrt\pi}\frac{\tau_{q_-}}{e^h-1},
&\zeta_{\ast}&=\tau_{q_-}^2\frac{e^h-1}{e^{3h}-1}.
\end{aligned}
$$

All weights and exponents are positive. Let $\varepsilon_a$, $\varepsilon_l$ and
$\tau_+=\tau_{q_+}$ be the alias bound, the bound of the merged term at the
largest distance $R_{\max}$, and the largest node:

<a id="cgs-eq-002"></a>
**Equation `CGS-EQ-002`**

$$
\begin{aligned}
\varepsilon_a&=\frac{2\sqrt2}{e^{\pi^2/(2h)}-1},\qquad
\varepsilon_l=\frac{hR_{\max}^5}{\sqrt\pi}\frac{\tau_{q_-}^5}{e^{5h}-1},\\
-\varepsilon_a-\varepsilon_l\left(\frac{r}{R_{\max}}\right)^5-\operatorname{erfc}(r\tau_+)
&\le rS(r)-1\le\varepsilon_a\qquad\left(r\ge\frac{1}{\sqrt2\,\tau_+}\right).
\end{aligned}
$$

For smaller $r$ the upper bound still holds and $S(r)>0$. There the sum
is finite while the kernel is not, so no pointwise relative accuracy is claimed;
the integral of the omitted large nodes is
[`CGS-EQ-105`](../../derivations/gausslet/mapped-integrals.md#cgs-eq-105). Beyond
$R_{\max}$ the lower bound holds too but grows. There the error of the
merged term is also at most $\omega_{\ast}$, so a charge outside the domain is
charged with its absolute amount times $\omega_{\ast}$.

The bounds hold for the exact sum with the nodes and weights above. Rounded
nodes, weights and exponentials add an evaluation error. $\varepsilon_a$,
$\varepsilon_l$ and the complementary error function are three **separate**
errors. A tolerance $\varepsilon$ limits each of the first two on its own, so
their sum can reach $2\varepsilon$; the third is set by $\tau_+$ and is not small near
the lower end of the range: at $r=1/(\sqrt2\tau_+)$ it is 0.317.
