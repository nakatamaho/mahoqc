# The point-charge model of the two-center integrals

M14, part A, proposed on 2027-01-01 by an AI agent, reviewed and judged by AI agents and accepted by the owner on that day. Derivation of the [formulation](../../formulation/nddo/two-center-integrals.md). From the papers come the model, that is the configurations of charges, the modified Coulomb law and the one-center conditions, and the replacement of one integral. The separations, explicit interactions, limits and conditions are derived here and then compared with the print in the [notes](../../notes/nddo/m14-pm6-notes.md#misprints). Exact program: [`verify_nddo_integrals.py`](../../../tools/symbolic/verify_nddo_integrals.py).

Assumptions: [NDI-AS-001](../../formulation/nddo/two-center-integrals.md#ndi-as-001), [STO-AS-001](../../formulation/nddo/slater-overlap.md#sto-as-001), and

<a id="ndi-as-002"></a>**NDI-AS-002.** $D_1,D_2,\rho_0,\rho_1,\rho_2$ are positive.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`NDI-EQ-101`](#ndi-eq-101) | Radial moments | [`NDI-EQ-002`](../../formulation/nddo/two-center-integrals.md#ndi-eq-002) |
| [`NDI-EQ-102`](#ndi-eq-102) | Modified reciprocal distance | [`NDI-EQ-004`](../../formulation/nddo/two-center-integrals.md#ndi-eq-004) |
| [`NDI-EQ-103`](#ndi-eq-103) | Explicit interactions, first atom of lower or equal order | [`NDI-EQ-004`](../../formulation/nddo/two-center-integrals.md#ndi-eq-004) |
| [`NDI-EQ-104`](#ndi-eq-104) | Exchange of the two atoms | [`NDI-EQ-004`](../../formulation/nddo/two-center-integrals.md#ndi-eq-004) |
| [`NDI-EQ-105`](#ndi-eq-105) | Leading terms | [`NDI-EQ-011`](../../formulation/nddo/two-center-integrals.md#ndi-eq-011) |
| [`NDI-EQ-106`](#ndi-eq-106) | One-center conditions as integrals | [`NDI-EQ-007`](../../formulation/nddo/two-center-integrals.md#ndi-eq-007) |
| [`NDI-EQ-107`](#ndi-eq-107) | Turned integral | [`NDI-EQ-009`](../../formulation/nddo/two-center-integrals.md#ndi-eq-009) |
| [`NDI-EQ-108`](#ndi-eq-108) | Molecular frame without local axes | [`NDI-EQ-010`](../../formulation/nddo/two-center-integrals.md#ndi-eq-010) |

## Moments

A product of two functions has the radial integrals

<a id="ndi-eq-101"></a>
**Equation `NDI-EQ-101`**

$$
A_l=\mathcal N_n(\zeta)\mathcal N_{n'}(\zeta')\int_0^{\infty}r^{n+n'+l}e^{-(\zeta+\zeta')r}\mathrm{d}r=\mathcal N_n(\zeta)\mathcal N_{n'}(\zeta')\frac{(n+n'+l)!}{(\zeta+\zeta')^{n+n'+l+1}} .
$$

The dipole of $\mathrm sp_z$ is the average of $\sqrt3\cos^2\theta$ times $A_1$, that is $A_1/\sqrt3$. Two charges $\pm\tfrac12$ at $\pm D_1$ have the dipole $D_1$. The traceless quadrupole $\tfrac12\langle3z^2-r^2\rangle$ of $p_zp_z$ is $\tfrac25A_2$, that of the linear charges is $2D_2^2$. The component $\tfrac32\langle xz\rangle$ of $p_xp_z$ is $\tfrac3{10}A_2$, that of the square is $\tfrac32D_2^2$. Both give $D_2^2=A_2/5$, and with equal functions $A_2=(2n+1)(2n+2)/(4\zeta^2)$. This is [`NDI-EQ-002`](../../formulation/nddo/two-center-integrals.md#ndi-eq-002) and [`NDI-EQ-003`](../../formulation/nddo/two-center-integrals.md#ndi-eq-003). All moments up to the quadrupole agree for all ten products, those across the axis included (NDI-TR-001). The trace $\langle r^2\rangle$ does not agree; it has no electrostatic effect outside the charges.

## Explicit interactions

Define the modified reciprocal distance with a shift $a$ along the axis and a squared shift $b^2$ across it:

<a id="ndi-eq-102"></a>
**Equation `NDI-EQ-102`**

$$
v_{ll'}(a,b)=\bigl[(R+a)^2+b^2+(\rho_l^A+\rho_{l'}^B)^2\bigr]^{-1/2} .
$$

A charge at height $a$ on $B$ contributes $+a$, one on $A$ contributes $-a$. Let $a_2=2D_2^A$, $b_2=2D_2^B$. The names $q$, $\mu_{\iota}$, $Q_{\iota}$, $Q_{xz}$ stand for the charges of order 0, of $\mathrm sp_{\iota}$, of order 2 of $p_{\iota}p_{\iota}$, and of $p_xp_z$. Collecting equal distances in [`NDI-EQ-004`](../../formulation/nddo/two-center-integrals.md#ndi-eq-004) gives

<a id="ndi-eq-103"></a>
**Equation `NDI-EQ-103`**

$$
\begin{aligned}
[q,q]&=v_{00}(0,0),\qquad [q,\mu_z]=\tfrac12v_{01}(D_1^B,0)-\tfrac12v_{01}(-D_1^B,0),\\
[q,Q_x]&=\tfrac12v_{02}(0,b_2)-\tfrac12v_{02}(0,0),\qquad [q,Q_z]=\tfrac14v_{02}(b_2,0)+\tfrac14v_{02}(-b_2,0)-\tfrac12v_{02}(0,0),\\
[\mu_x,\mu_x]&=\tfrac12v_{11}(0,D_1^A-D_1^B)-\tfrac12v_{11}(0,D_1^A+D_1^B),\\
[\mu_z,\mu_z]&=\tfrac14\sum_{\pm}v_{11}(\pm(D_1^A-D_1^B),0)-\tfrac14\sum_{\pm}v_{11}(\pm(D_1^A+D_1^B),0),\\
[\mu_x,Q_{xz}]&=\tfrac14\sum_{\pm}\pm\bigl[v_{12}(\pm D_2^B,D_1^A-D_2^B)-v_{12}(\pm D_2^B,D_1^A+D_2^B)\bigr],\\
[\mu_z,Q_x]&=\tfrac14\sum_{\pm}\pm\bigl[v_{12}(\mp D_1^A,b_2)-v_{12}(\mp D_1^A,0)\bigr],\\
[\mu_z,Q_z]&=\tfrac18\sum_{\pm}\pm\bigl[v_{12}(b_2\mp D_1^A,0)+v_{12}(-b_2\mp D_1^A,0)-2v_{12}(\mp D_1^A,0)\bigr],\\
[Q_x,Q_x]&=\tfrac18\sum_{\pm}v_{22}(0,a_2\pm b_2)-\tfrac14v_{22}(0,a_2)-\tfrac14v_{22}(0,b_2)+\tfrac14v_{22}(0,0),\\
[Q_x,Q_y]&=\tfrac14v_{22}\bigl(0,\sqrt{a_2^2+b_2^2}\bigr)-\tfrac14v_{22}(0,a_2)-\tfrac14v_{22}(0,b_2)+\tfrac14v_{22}(0,0),\\
[Q_x,Q_z]&=\tfrac18\sum_{\pm}\bigl[v_{22}(\pm b_2,a_2)-v_{22}(\pm b_2,0)\bigr]-\tfrac14v_{22}(0,a_2)+\tfrac14v_{22}(0,0),\\
[Q_z,Q_z]&=\tfrac1{16}\sum_{\pm\pm'}v_{22}(\pm a_2\pm'b_2,0)-\tfrac18\sum_{\pm}\bigl[v_{22}(\pm a_2,0)+v_{22}(\pm b_2,0)\bigr]+\tfrac14v_{22}(0,0),\\
[Q_{xz},Q_{xz}]&=\tfrac18\sum_{\pm}\bigl[v_{22}(\pm(D_2^A-D_2^B),D_2^A-D_2^B)-v_{22}(\pm(D_2^A-D_2^B),D_2^A+D_2^B)\\
&\qquad-v_{22}(\pm(D_2^A+D_2^B),D_2^A-D_2^B)+v_{22}(\pm(D_2^A+D_2^B),D_2^A+D_2^B)\bigr] .
\end{aligned}
$$

Turning the axis round exchanges the atoms and changes the sign of every $z$:

<a id="ndi-eq-104"></a>
**Equation `NDI-EQ-104`**

$$
[M_{l'},M_l]_{AB}=(-1)^{l+l'}[M_l,M_{l'}]_{BA} .
$$

An integral is the sum over the orders of its products, for example $(\mathrm ss|p_zp_z)=[q,q]+[q,Q_z]$. Interactions with $y$ for $x$ are equal. Others vanish because of $x\to-x$ or $y\to-y$, except that of $p_xp_y$ with $p_xp_y$, which is not needed: [`NDI-EQ-009`](../../formulation/nddo/two-center-integrals.md#ndi-eq-009) replaces it. The program compares the other 99 integrals with the sum over charges and the last one with [`NDI-EQ-009`](../../formulation/nddo/two-center-integrals.md#ndi-eq-009), as identities in the separations (NDI-TR-002).

<a id="large-distance"></a>
## Large distance

Expanding $v_{ll'}$ in $1/R$, the lowest power is $R^{-l-l'-1}$, and its coefficient does not contain the additive terms, which enter with $\rho^2/R^2$:

<a id="ndi-eq-105"></a>
**Equation `NDI-EQ-105`**

$$
\begin{aligned}
&[q,q]\to\frac1R,\quad [q,\mu_z]\to-\frac{D_1^B}{R^2},\quad [q,Q_z]\to\frac{2(D_2^B)^2}{R^3},\quad [q,Q_x]\to-\frac{(D_2^B)^2}{R^3},\\
&[\mu_z,\mu_z]\to-\frac{2D_1^AD_1^B}{R^3},\quad [\mu_x,\mu_x]\to\frac{D_1^AD_1^B}{R^3},\\
&[\mu_z,Q_z]\to\frac{6D_1^A(D_2^B)^2}{R^4},\quad [\mu_z,Q_x]\to-\frac{3D_1^A(D_2^B)^2}{R^4},\quad [\mu_x,Q_{xz}]\to-\frac{3D_1^A(D_2^B)^2}{R^4},\\
&\{[Q_z,Q_z],[Q_x,Q_z],[Q_x,Q_x],[Q_x,Q_y],[Q_{xz},Q_{xz}]\}\to\{24,-12,9,3,-12\}\frac{(D_2^AD_2^B)^2}{R^5} .
\end{aligned}
$$

The program obtains the same numbers from derivatives of $1/R$ contracted with the moments of the products (NDI-TR-003). The replaced integral has the limit $\tfrac12(9-3)=3$, equal to that of the square charges.

A closed p shell is not seen as a sphere by a **charge**. Two $[q,Q_x]$ and one $[q,Q_z]$ cancel in $R^{-3}$ only, and a term of order $R^{-5}$ remains. Next to a neutral atom with s electrons only there is no such term, since its charge is zero ([`NDO-EQ-106`](nddo.md#ndo-eq-106)).

## One-center conditions

At $R=0$ and with equal atoms the charges of order $l$ give

<a id="ndi-eq-106"></a>
**Equation `NDI-EQ-106`**

$$
h_{\mathrm{sp}}=\frac18\int_0^{D_1^2}\frac{\mathrm{d}x}{(\rho_1^2+x)^{3/2}},\qquad h_{\mathrm{pp}}=\frac3{32}\int_0^{D_2^2}\int_0^{D_2^2}\frac{\mathrm{d}x\mathrm{d}y}{(\rho_2^2+x+y)^{5/2}} .
$$

For the quadrupole these are the square charges: distances 0, $2D_2$ and $2\sqrt2D_2$ and the sum $2\rho_2$ of the additive terms. Integration gives the differences in [`NDI-EQ-006`](../../formulation/nddo/two-center-integrals.md#ndi-eq-006) and [`NDI-EQ-007`](../../formulation/nddo/two-center-integrals.md#ndi-eq-007), and division by the sums of roots the forms without subtraction (NDI-TR-004).

The rest is an argument and not a result of the program. The integrands are positive and fall with $\rho$. So $h$ falls strictly, from $\infty$ at $\rho\to0$, where $h\approx1/(4\rho_1)$ or $1/(8\rho_2)$, to 0. This proves the existence for $h>0$ and the absence of a solution for $h\le0$. The largest value of an integrand, at $x=y=0$, gives $h_{\mathrm{sp}}\le D_1^2/(8\rho_1^3)$ and $h_{\mathrm{pp}}\le3D_2^4/(32\rho_2^5)$, the bounds of [`NDI-EQ-008`](../../formulation/nddo/two-center-integrals.md#ndi-eq-008). They are good starting values if $D\ll\rho$.

## Rotation about the axis

The local $x$ axis is arbitrary, so the integrals must keep their form if $x$ and $y$ turn by an angle $w$. Only the products $p_xp_x$, $p_yp_y$, $p_xp_y$ on both atoms matter; the others have the form of a vector and keep it. Let $J=(xx|xx)=(yy|yy)$, $K=(xx|yy)$, $L=(xy|xy)$. Then

<a id="ndi-eq-107"></a>
**Equation `NDI-EQ-107`**

$$
(x'x'|x'x')=J(\cos^4w+\sin^4w)+2K\cos^2w\sin^2w+4L\cos^2w\sin^2w=J-2\cos^2w\sin^2w(J-K-2L) .
$$

It equals $J$ for every $w$ only if $L=\tfrac12(J-K)$, and with this all 16 integrals keep their values (NDI-TR-005). The charges of the model give $L\ne\tfrac12(J-K)$, since the linear and the square quadrupole differ beyond their moments. [`NDI-EQ-009`](../../formulation/nddo/two-center-integrals.md#ndi-eq-009) removes the difference by definition. Then the choice of the first two rows of $O$ in [`NDI-EQ-010`](../../formulation/nddo/two-center-integrals.md#ndi-eq-010) has no effect (NDI-TR-006).

Since $T$ is arbitrary up to this choice, the integrals can be written with $\mathbf e$ alone. With $(\cdot|\cdot)$ on the right in the local frame and $z$ along $\mathbf e$:

<a id="ndi-eq-108"></a>
**Equation `NDI-EQ-108`**

$$
\begin{aligned}
(\mathrm{ss}|\mathrm sp_{\iota})&=e_{\iota}(\mathrm{ss}|\mathrm sz),\qquad(\mathrm{ss}|p_{\iota}p_{\kappa})=\delta_{\iota\kappa}(\mathrm{ss}|xx)+e_{\iota}e_{\kappa}\bigl[(\mathrm{ss}|zz)-(\mathrm{ss}|xx)\bigr],\\
(\mathrm sp_{\iota}|\mathrm sp_{\kappa})&=\delta_{\iota\kappa}(\mathrm sx|\mathrm sx)+e_{\iota}e_{\kappa}\bigl[(\mathrm sz|\mathrm sz)-(\mathrm sx|\mathrm sx)\bigr],\\
(\mathrm sp_{\iota}|p_{\kappa}p_{\lambda})&=e_{\iota}\delta_{\kappa\lambda}(\mathrm sz|xx)+(\delta_{\iota\kappa}e_{\lambda}+\delta_{\iota\lambda}e_{\kappa})(\mathrm sx|xz)+e_{\iota}e_{\kappa}e_{\lambda}\bigl[(\mathrm sz|zz)-(\mathrm sz|xx)-2(\mathrm sx|xz)\bigr],\\
(p_{\iota}p_{\kappa}|p_{\lambda}p_{\tau})&=\delta_{\iota\kappa}\delta_{\lambda\tau}K+e_{\iota}e_{\kappa}\delta_{\lambda\tau}\bigl[(zz|xx)-K\bigr]+\delta_{\iota\kappa}e_{\lambda}e_{\tau}\bigl[(xx|zz)-K\bigr]+(\delta_{\iota\lambda}\delta_{\kappa\tau}+\delta_{\iota\tau}\delta_{\kappa\lambda})L\\
&\quad+(e_{\iota}e_{\lambda}\delta_{\kappa\tau}+e_{\iota}e_{\tau}\delta_{\kappa\lambda}+e_{\kappa}e_{\lambda}\delta_{\iota\tau}+e_{\kappa}e_{\tau}\delta_{\iota\lambda})\bigl[(xz|xz)-L\bigr]\\
&\quad+e_{\iota}e_{\kappa}e_{\lambda}e_{\tau}\bigl[(zz|zz)-(zz|xx)-(xx|zz)+K-4(xz|xz)+2L\bigr],
\end{aligned}
$$

and the same with the two atoms exchanged. $K$ and $L=\tfrac12(J-K)$ are those above. The program compares all 256 components with [`NDI-EQ-010`](../../formulation/nddo/two-center-integrals.md#ndi-eq-010) for an oblique bond (NDI-TR-006). This form is the oracle for the rotation in the code.

The replaced integral need not go to $h_{\mathrm{pp}}$ for $R\to0$; for $\rho_2=D_2=1$ it does not (NDI-TR-007). This has no consequence: the condition [`NDI-EQ-007`](../../formulation/nddo/two-center-integrals.md#ndi-eq-007) is that of the square charges, and one-center integrals are never taken from the two-center formula.
