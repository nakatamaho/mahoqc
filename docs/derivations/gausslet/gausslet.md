# One-dimensional gausslet: derivations

G0, 2026-12-21; reviewed 2026-12-24, accepted by the owner on 2026-12-24. See the [notes](../../notes/gausslet/g0-gausslet-notes.md),
[notation](../../formulation/notation.md#gausslet-notation), [normative results](../../formulation/gausslet/gausslet.md),
[design](../../design/gausslet.md) and [verification](../../verification/gausslet.md).
Source equation numbers below are external, not MahoQC IDs.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`TWV-EQ-101`](#twv-eq-101) | Reflection spaces of a triple | [`TWV-EQ-001`](../../formulation/gausslet/gausslet.md#twv-eq-001) |
| [`TWV-EQ-102`](#twv-eq-102) | Ordinary and alternating Taylor coefficients | [`TWV-EQ-003`](../../formulation/gausslet/gausslet.md#twv-eq-003) |
| [`TWV-EQ-103`](#twv-eq-103) | Depth-two reduction | [`TWV-EQ-003`](../../formulation/gausslet/gausslet.md#twv-eq-003) |
| [`TWV-EQ-104`](#twv-eq-104) | Polynomial reconstruction on the lattice | [`TWV-EQ-004`](../../formulation/gausslet/gausslet.md#twv-eq-004) |
| [`TWV-EQ-105`](#twv-eq-105) | Flatness from channel energy | [`TWV-EQ-004`](../../formulation/gausslet/gausslet.md#twv-eq-004) |
| [`GLT-EQ-101`](#glt-eq-101) | Fine Gram spectrum | [`GLT-EQ-001`](../../formulation/gausslet/gausslet.md#glt-eq-001) |
| [`GLT-EQ-102`](#glt-eq-102) | Positive convolution inverse square root | [`GLT-EQ-002`](../../formulation/gausslet/gausslet.md#glt-eq-002) |
| [`GLT-EQ-103`](#glt-eq-103) | Composition and isometry | [`GLT-EQ-003`](../../formulation/gausslet/gausslet.md#glt-eq-003) |
| [`GLT-EQ-104`](#glt-eq-104) | Moment generating function | [`GLT-EQ-004`](../../formulation/gausslet/gausslet.md#glt-eq-004) |
| [`GLT-EQ-105`](#glt-eq-105) | Reciprocal-image error in reproduction | [`GLT-EQ-005`](../../formulation/gausslet/gausslet.md#glt-eq-005) |
| [`GLT-EQ-106`](#glt-eq-106) | Weighted sampling remainder | [`GLT-EQ-005`](../../formulation/gausslet/gausslet.md#glt-eq-005) |
| [`GLT-EQ-107`](#glt-eq-107) | Defect of the integral diagonal rule for a product | [`GLT-EQ-005`](../../formulation/gausslet/gausslet.md#glt-eq-005) |
| [`GLT-EQ-108`](#glt-eq-108) | Distance of a computed truncated least-squares solution | [`GLT-EQ-108`](#glt-eq-108) |
| [`GLT-EQ-109`](#glt-eq-109) | Clenshaw–Curtis remainder of the Fourier share | [`GLT-EQ-109`](#glt-eq-109) |

## From a local rotation to three sequences

**TWV-AS-001.** Real angles, infinite integer lattice, finite depth $N\ge1$.
Use synthesis columns as in [Evenbly and White (2018)](../../references/bibliography.md#evenbly-white-2018),
Eq. (1), Fig. 5 and Eqs. (38)–(45). From left to right subtract two
from (1,2,3), (4,5,6). Input 2 becomes the center at zero. On (3,4)
the $\pi/4$ columns are $(1,-1)^T/\sqrt{2}$ and $(1,1)^T/\sqrt{2}$:
3 gives $b^-$, 4 gives $b^+$ on shifting the input pair to (1,2) and
applying the layers. This follows the gate and caption rather than the
reversed residue labels of Eq. (45) in this orientation.
In cell $j$ take the entries at $3j-1,3j,3j+1$ as $(u,v,w)$. Reflection
has two even directions and one odd direction. A rotation connected to
the identity **within the reflection-commuting subgroup** must
fix the odd direction and rotate the even plane. In our orientation:

<a id="twv-eq-101"></a>
**Equation `TWV-EQ-101`**

$$
e=(u+w)/\sqrt{2},\quad o=(u-w)/\sqrt{2},\qquad
\binom{e'}{v'}=
\begin{pmatrix}\cos\theta&\sin\theta\\-\sin\theta&\cos\theta\end{pmatrix}
\binom{e}{v},\qquad o'=o .
$$

The sum of squared moduli is unchanged, and negating the angle inverts
this operation. Each interlayer exchange pairs the right entry of a cell
with the left of the next. The central impulses and the normalized sums
and differences on these same disjoint pairs form a complete starting
basis. Thus the three families remain complete and mutually orthonormal
for **any** angles, also on complex vectors by linear extension. The
exchanges and triple layers commute with translation by three and with
reflection about zero or $3/2$. The initial central impulse, edge sum and
edge difference therefore keep their even, even and odd parities about
their respective centers. After the first triple layer they fill at most
one or two cells. Each exchange can reach only one additional cell on
each side; this yields the bounds in [`TWV-EQ-002`](../../formulation/gausslet/gausslet.md#twv-eq-002).

## Conditions, not angle data

For a column $y$ centered at $s$, expand its transform about zero or
$\pi$, dropping the constant phase due to centering. Let $e_0$ be 0 or 1.

<a id="twv-eq-102"></a>
**Equation `TWV-EQ-102`**

$$
\sum_n (-1)^{e_0 n} y_n \exp[-\mathrm i z(n-s)]
=\sum_{m\ge0}\frac{(-\mathrm i z)^m}{m!}
\sum_n (-1)^{e_0 n}(n-s)^m y_n .
$$

Each inner sum is a finite trigonometric polynomial in the angles by
[`TWV-EQ-101`](#twv-eq-101). Centering is an invertible triangular change
of consecutive moment rows by binomial expansion. Under reflection the
alternating sign is preserved at a site but reversed at an edge. Thus
ordinary orders give one nontrivial detail equation each, alternating
scaling orders only one per even degree. For the full type I three-band
alternative, the alternating edge sum supplies the odd degrees. This
explains the distinct systems in [`TWV-EQ-003`](../../formulation/gausslet/gausslet.md#twv-eq-003)
from external Eqs. (47)–(48). Row counting is not an existence, rank or
uniqueness theorem.

**TWV-TR-001.** At zero frequency the two outer entries have equal weight;
exchanging them across cells does not affect their aggregate. The angle
therefore adds across layers. Against alternating signs an exchange flips
the aggregate outer coordinate, not the center, so successive angles
subtract. For two layers put $A=\theta_1+\theta_2$, $B=\theta_2-\theta_1$.
For the linear detail, propagate the difference of the two edge impulses
divided by $\sqrt{2}$, left positive. After the first layer the difference
between right and left entries in the left cell is $1/\sqrt{2}$; the
reflected cell has the same difference. Exchanges send those entries to
cells one step away, reversing their within-cell offsets. Each incoming
outer entry at the second layer contributes total mass
$D=\cos\theta_2-\sin\theta_2/\sqrt{2}$, preserving its odd offset.
The cell-center contribution is $3\sqrt{2}D$ and the offset is $-\sqrt{2}$.
The remaining contribution weights each starting cell center by the mass
from its impulse after both layers. This mass is the same for either outer
impulse before applying the difference signs, and is zero when the ordinary
constant detail vanishes. Hence on that branch:

<a id="twv-eq-103"></a>
**Equation `TWV-EQ-103`**

$$
\sum_n b_n^+=\sqrt{2}\cos A-\sin A=0,\qquad
\sum_n(-1)^n c_n=\cos B-\sqrt{2}\sin B,\qquad
\sum_n(n-3/2)b_n^-=\sqrt{2}(3D-1).
$$

Take the positive scaling sum and the small positive solutions. W212 has
$A=\arctan\sqrt{2}$ and $B=\arctan(1/\sqrt{2})$. W220 has the same $A$
but $D=1/3$; combine sine and cosine to obtain
$\theta_2=\arccos(\sqrt{2/3}/3)-\arctan(1/\sqrt{2})$.
This derivation needs no starting angles.

## What low moments imply

**TWV-TR-002.** Apply analysis and synthesis to $P(n)$ of degree below
$L$. Although not square summable, every output coordinate uses only a
finite neighborhood, so use a large enough finite window for that coordinate.
The shifted detail sums vanish by binomial expansion. The surviving part is

<a id="twv-eq-104"></a>
**Equation `TWV-EQ-104`**

$$
P(n)=\sum_j c_{n-3j}\sum_k c_k P(3j+k).
$$

There is a stronger consequence in this specific symmetric orthogonal
setting. For $Y(z)=\sum_n y_n\exp(-\mathrm i nz)$ write $C,B_+,B_-$ for
the three transforms. Group the sequence by residues modulo three. The
matrix of transforms of these three residue components of the columns at
$3z$ is unitary: its column inner products are Fourier series of the
stride-three correlations. Multiplying on the left by the row of three
unit phases for the residues preserves its squared norm, three. Therefore

<a id="twv-eq-105"></a>
**Equation `TWV-EQ-105`**

$$
|C(z)|^2=3-|B_+(z)|^2-|B_-(z)|^2=3-O(z^{2L}),\qquad
C(z)=\sqrt{3}+O(z^{2L}).
$$

The second step needs a real even transform and the positive sign at zero.
Taylor comparison gives at least $2L$ point-moment orders, as observed for
White's four filters (2017, Eq. (11) and following discussion). If one
detail first fails at degree $L$, its squared leading term cannot cancel
and the order is exactly $2L$. Do not infer an exact order from a requested
minimum, a nonsymmetric bank or the label alone. White (p. 244102-5)
reports differing point orders for the same labels; this argument does
not explain that observation. Under these hypotheses identical actual
first failures imply identical doubled orders.

## From normalized Gaussians to orthonormal translates

**GLT-AS-001.** Infinite uniform line, positive finite spacing and width,
finite number of transforms. Use the full fine orthogonalization option
of [White (2017)](../../references/bibliography.md#white-2017), Eqs. (8),
(10), (14), not the compact optimization of Sec. V. The text below
Eq. (14) names the overlap of the transformed functions, but states that
the fine functions become orthonormal. For the positive symmetric
orthogonalizer the required inverse root is that of the **fine** overlap, as
in Eq. (8); we take that reading. Other orthogonalizers differ from it by an
orthogonal transformation.
White's Gaussian, Eq. (3), has unit height; ours has unit norm. This
rescales the fine coefficients, not the final functions. Put $s=\rho d$.
Completing the square for two unit-norm Gaussians leaves the constant
$(nd)^2/(4s^2)$ in the negative exponent. The periodic Gaussian on the
right below has Fourier coefficients $S_n$ by integrating over all periods
and evaluating the Gaussian integral, so

<a id="glt-eq-101"></a>
**Equation `GLT-EQ-101`**

$$
S_n=\exp[-n^2/(4\rho^2)],\qquad
S(z)=\sum_n S_n e^{-\mathrm i nz}
=2\sqrt{\pi}\rho\sum_{k\in\mathbb Z}\exp[-\rho^2(z+2\pi k)^2].
$$

The nearest image gives a positive uniform lower bound on the real axis.
The series is entire and periodic, so by compactness its real part stays
positive in some strip around that axis. The positive inverse square root
continues analytically there. Shifting the Fourier coefficient contour
up or down by a smaller distance $b>0$ bounds $|q_n|$ by a constant times
$e^{-b|n|}$. For the fine functions $g_n$ of [`GLT-EQ-001`](../../formulation/gausslet/gausslet.md#glt-eq-001)
take $F_j=\sum_n q_{n-j}g_n$. The Fourier series of their overlaps is

<a id="glt-eq-102"></a>
**Equation `GLT-EQ-102`**

$$
Q(z)=S(z)^{-1/2},\qquad
\sum_j\langle F_0,F_j\rangle e^{-\mathrm i jz}=Q(z)^{\ast} S(z)Q(z)=1.
$$

**Independent strip estimate for three widths.** For $\rho=3/4,1,5/4$
put $A=\pi^2\rho^2$, $b=1/(8\rho^2)$ and take $z=x+\mathrm i y$,
$|x|\le\pi$, $|y|\le b$. Both series in [`GLT-EQ-101`](#glt-eq-101)
converge locally uniformly also off the real axis. Divide the real part
by $2\sqrt{\pi}\rho e^{\rho^2 y^2}$. Each image at $u=x+2\pi k$
then contributes $e^{-\rho^2 u^2}\cos(2\rho^2uy)$. Its phase magnitude
is at most $|u|/4$, so the central term contributes at least
$e^{-A}/\sqrt{2}$ and every other term through distance $2\pi$ is
nonnegative. Each bin $[\ell\pi,(\ell+1)\pi)$ contains at most one
image distance from each side. The adverse contribution is thus at most
$2\sum_{\ell\ge2}e^{-A\ell^2}\le2e^{-4A}/(1-e^{-5A})$ by successive
ratios. Since $A>5$, $2e^{-3A}/(1-e^{-5A})<1/\sqrt{2}$. Restoring
the prefactor and using $e^{\rho^2y^2}\ge1$ gives the positive lower
bound $M=2\sqrt{\pi}\rho(e^{-A}/\sqrt{2}-2e^{-4A}/(1-e^{-5A}))$
for $\Re S$. No general width range is assumed for this estimate.

The principal inverse root is periodic and analytic through the closed
strip; opposite vertical sides cancel for integer Fourier indices.
Shift the coefficient integral with factor $e^{\mathrm i nz}$ to
$y=\operatorname{sgn}(n)b$, giving $|q_n|\le M^{-1/2}e^{-b|n|}$.
For first omitted positive index $h$ and integer weight order $m\ge0$,
$r_h=e^{-b}((h+2)/(h+1))^m$ bounds all subsequent ratios since they
are nonincreasing. Once $r_h<1$, summing both tails gives
$\sum_{|n|\ge h}(1+|n|)^m|q_n|\le 2(1+h)^m e^{-bh}/(\sqrt M(1-r_h))$.

By [`GLT-EQ-102`](#glt-eq-102) overlaps are exactly the identity before truncation. Gaussian
derivatives are polynomials times Gaussians. Exponential decay of $q$
permits termwise differentiation of any fixed order and integration with
any polynomial weight. For example multiply by $e^{b'|t|/d}$ with $0<b'<b$,
use $|t|/d\le |n|+|t/d-n|$, and bound each weighted Gaussian derivative
uniformly. Finite masks preserve this localization, not compact support.

**GLT-TR-001.** At step $r$ let $F^{[r]}_j=\sum_k c^{[r]}_k F^{[r-1]}_{3j+k}$
with $F^{[0]}_j=F_j$. A shift by $k$ at that step means $3^{r-1}k$ fine
sites. Multiplying the resulting generating series, and independently
contracting the preceding identity metric, gives

<a id="glt-eq-103"></a>
**Equation `GLT-EQ-103`**

$$
D_R(z)=Q(z)\prod_{r=1}^R C^{[r]}(3^{r-1}z),\qquad
\langle F^{[r]}_j,F^{[r]}_l\rangle
=\sum_n c^{[r]}_{n-3j}c^{[r]}_{n-3l}=\delta_{jl}.
$$

In particular, if $D_R(z)=\sum_n d^{[R]}_n e^{-\mathrm i nz}$ then
$G_j(t)=\sum_n d^{[R]}_n g_{n+3^Rj}(t)$: every tap multiplies a Gaussian
of the original width, not one broadened at each step.

Writing the old shape in units of its spacing and the new in units of
three times that spacing gives the unnormalized update
$f_{\rm new}(u)=\sum_k c_k f(3u-k)$ of White's Eq. (10). For shapes
normalized in their own dimensionless coordinates the right side needs
$\sqrt{3}$, since the change of variable divides the integral of the
squared modulus by three. Physical functions above keep their amplitudes.
No infinite refinement limit is taken.

## Continuous moments, reproduction and sampling

**GLT-TR-002.** Write $G_j=F^{[R]}_j$, $a=3^R d$. Translating a Gaussian
and completing the square against a real exponential gives, near $v=0$,

<a id="glt-eq-104"></a>
**Equation `GLT-EQ-104`**

$$
\int_{\mathbb R} e^{v(t-ja)}G_j(t)\,\mathrm{d}t
=(2\sqrt{\pi}s)^{1/2} e^{s^2 v^2/2}D_R(\mathrm i d v).
$$

At zero the masks contribute $3^{R/2}$; dividing out the zero-frequency
Gram factor gives the weight in [`GLT-EQ-004`](../../formulation/gausslet/gausslet.md#glt-eq-004).
For higher derivatives the central image in [`GLT-EQ-101`](#glt-eq-101)
would cancel the Gaussian exponential exactly if alone. The other images
leave small but nonzero even-moment defects, possibly amplified at high
orders. All odd moments vanish by parity. Use the minimum $L$ over stages
for the guaranteed mask order in [`TWV-EQ-105`](#twv-eq-105).

To see why continuous fitting is a different question, form the fine comb
with coefficients $e^{vnd-s^2v^2/2}$. Complete the square again: after
removing $e^{vt}$ this is a shifted periodic Gaussian sum. Integrating one
period against each Fourier mode gives

<a id="glt-eq-105"></a>
**Equation `GLT-EQ-105`**

$$
\frac{d}{\int g_0(t)\,\mathrm{d}t}
\sum_n e^{vnd-s^2v^2/2}g_n(t)
=e^{vt}\sum_k e^{-2\pi^2\rho^2 k^2}e^{2\pi\mathrm i k(t+s^2v)/d}.
$$

Differentiate $m<L$ times at zero. The left coefficients are polynomials
in $n$ of degree $m$; the central term on the right is $t^m$. Passing to
$F$ convolves coefficients with the inverse of $q$, whose symbol $\sqrt S$
has the same strip argument. Convolution preserves polynomial degree by
binomial expansion and nonzero sum. Repeated [`TWV-EQ-104`](#twv-eq-104)
then puts the same approximate polynomial in the final span. The discarded
images give explicit defects on bounded intervals, not exact completeness
on the line. Using samples instead of these constructed coefficients is a
separate test. At higher degrees the differentiated fine comb still
exists, but the analysis of its coefficient polynomial at the first
failed detail order contains its nonzero leading coefficient times that
detail moment. Discarding the channel then costs more than an image
estimate can certify (already linear for the small W212 solution by
[`TWV-EQ-103`](#twv-eq-103)).

For a smooth test $f$ with bounded derivative of order $M\ge1$, expand at
$t_j=ja$, integrate, and apply the absolute Taylor remainder with centered
moments $M_m$ from [`GLT-EQ-004`](../../formulation/gausslet/gausslet.md#glt-eq-004):

<a id="glt-eq-106"></a>
**Equation `GLT-EQ-106`**

$$
\left|\int G_j f\,\mathrm{d}t-w_j f(t_j)\right|
\le \sum_{m=1}^{M-1}\frac{|M_m f^{(m)}(t_j)|}{m!}
+\frac{\sup_t |f^{(M)}(t)|}{M!}\int |G_j(t)| |t-t_j|^M\,\mathrm{d}t .
$$

For fixed dimensionless shape the last integral scales as $a^{M+1/2}$.
Let $I_j(f)=\int G_j f\,\mathrm{d}t$ and $E_j(f)=I_j(f)-w_j f(t_j)$,
with $w_j\ne0$ by [`GLT-EQ-004`](../../formulation/gausslet/gausslet.md#glt-eq-004).
Insert $I_j(g)=w_jg(t_j)+E_j(g)$ for $g=Uf,U,f$. The point products cancel:

<a id="glt-eq-107"></a>
**Equation `GLT-EQ-107`**

$$
I_j(Uf)-\frac{I_j(U)I_j(f)}{w_j}
=E_j(Uf)-U(t_j)E_j(f)-f(t_j)E_j(U)-\frac{E_j(U)E_j(f)}{w_j}.
$$

This is the smooth-action rationale for the integral diagonal rule
(White, Eqs. (16)–(20), (24)), not an elementwise error estimate for
rapidly varying basis products or a bound for the Coulomb kernel.

## Error bounds of two measurement tools

Both bounds serve the G0 [measurements](../../verification/gausslet.md#measured-quantities)
only. They are derived here from elementary matrix and complex analysis,
without a published error estimate. Symbols are local to each paragraph.

<a id="glt-as-002"></a>
**GLT-AS-002.** $A$ is a real $N\times m$ matrix, $N\ge m$, and $y$ a real
target. The numbers $s_1\ge\dots\ge s_m\ge0$ and the matrices $\tilde U$
($N\times m$) and $\tilde V$ ($m\times m$) are approximate thin factors with
finite entries, and $s_1>0$. Orthogonality and reconstruction are not assumed:
their defects are $l$, $r$ and part of $\eta$ below. Dimensions, finite entries,
signs and the order of the $s_i$ **are** assumed and have to be checked before
use. No defect shows a wrong order. Exchanging a kept and a rejected triplet
changes neither the product nor $l$ and $r$, but puts a rejected direction into
the kept space, and the bound fails.
Norms are Euclidean and spectral; a Frobenius norm bounds the spectral one.
Let $l\ge\lVert\tilde U^T\tilde U-1\rVert$, $r\ge\lVert\tilde V^T\tilde V-1\rVert$
and let $\eta$ be at least $\lVert A-\tilde U\,\mathrm{diag}(s)\tilde V^T\rVert+(l+r+lr)s_1$.
Rank $k$ is kept, $1\le k\le m$, $s_k>0$, and $s_{m+1}=0$.

**GLT-TR-003.** *Orthonormal factors.* In the polar form $\tilde U=UP$ the
columns of $U$ are orthonormal and $P\ge0$. Since $|x-1|\le|x^2-1|$ for
$x\ge0$, $\lVert\tilde U-U\rVert=\lVert P-1\rVert\le l$; likewise
$\lVert\tilde V-V\rVert\le r$. Expanding the product of three factors shows
that $B=U\,\mathrm{diag}(s)V^T$, a matrix with the exact singular values
$s_i$, satisfies $\lVert A-B\rVert\le\eta$. By the min-max characterization
the singular values of $A$ differ from $s_i$ by at most $\eta$. If the cutoff
separates $s_k-\eta$ from $s_{k+1}+\eta$, also relative to every possible
largest singular value, then the exact truncation keeps the same rank $k$.

*Angle of the kept spaces.* Let $U_1,V_1,S_1$ be the kept part of $B$,
$U_1',V_1'$ the exact kept singular vectors of $A$, and $U'',V''$ orthonormal
bases of their full orthogonal complements. Put $X=U''^TU_1$, $Y=V''^TV_1$,
$E=A-B$ and $\Sigma''=U''^TAV''$, whose norm is at most $\nu=s_{k+1}+\eta$.
Multiplying $A=B+E$ from both sides gives
$XS_1=\Sigma''Y-U''^TEV_1$ and $YS_1=\Sigma''^TX-V''^TE^TU_1$. The larger of
the two norms therefore satisfies $s_k\max\le\nu\max+\eta$. Hence for
$s_k>\nu$ both are at most $\theta=\eta/(s_k-\nu)$. The left complement
includes the directions outside the range of $A$, where $\Sigma''$ is zero;
for $k=m$ the space $V''$ is empty and the bound still holds.

*Two pseudoinverses.* Let $M=V_1S_1^{-1}U_1^T$, and let $K$ be the exact
truncated pseudoinverse of $A$, so that $AK=U_1'U_1'^T$. Then
$My-Ky=MU''U''^Ty-(1-MA)Ky$. The first factor obeys
$\lVert MU''\rVert\le\theta/s_k$. In the second, $MB=V_1V_1^T$ and $Ky$ lies
in the span of $V_1'$. For two subspaces of equal dimension the sines of the
angles are the same in either direction, so
$\lVert(1-V_1V_1^T)V_1'\rVert=\lVert Y\rVert\le\theta$, and
$\lVert(1-MA)Ky\rVert\le\tau\lVert Ky\rVert$ with $\tau=\theta+\eta/s_k$.

*Computed quantities.* Let $\tilde U_1,\tilde V_1$ be the kept columns,
$b=\lVert y\rVert$ and $e=\lVert y-\tilde U_1\tilde U_1^Ty\rVert$. Replacing
$\tilde U_1$ by $U_1$ costs at most $2l+l^2$ in the projector, thus
$\lVert U''^Ty\rVert\le e+(\theta+2l+l^2)b$. The stored coefficients $x$, of
norm at most $c$, differ by at most $v_0$ from
$\tilde V_1S_1^{-1}\tilde U_1^Ty$, and this vector differs from $My$ by at most
$(l+r+lr)b/s_k$. Use $\lVert My\rVert\le c+v$ and
$\lVert Ky\rVert\le\lVert My\rVert+\lVert My-Ky\rVert$, and solve for the last
norm. For $s_k>\nu$ and $\tau<1$:

<a id="glt-eq-108"></a>
**Equation `GLT-EQ-108`**

$$
\begin{aligned}
v&=v_0+(l+r+lr)b/s_k,\qquad
\theta=\frac{\eta}{s_k-s_{k+1}-\eta},\qquad \tau=\theta+\eta/s_k,\\
\lVert x-Ky\rVert&\le\frac{1}{1-\tau}
\left(\frac{\theta\,[e+(\theta+2l+l^2)b]}{s_k}+\tau(c+v)\right)+v .
\end{aligned}
$$

The terms with $l$ and $r$ are the cost of factors that are not orthonormal.
The equation holds only under [GLT-AS-002](#glt-as-002) with a kept rank $k\ge1$.
Without a positive gap $s_k-\nu$ or with $\tau\ge1$ this estimate gives no bound.

**GLT-AS-003.** Let $h=3^{-R}$, $\sigma=\rho h$ and real taps $d_n$, finitely
many. By [`GLT-EQ-103`](#glt-eq-103) and the Gaussian transform, Parseval gives
the squared norm of $\sqrt a\,G_0(ax)$ below angular frequency $\pi$ as
$2\sigma\sqrt\pi\int_0^1 f(u)\,\mathrm{d}u$ with
$f(u)=|\sum_n d_ne^{-\mathrm i n\pi hu}|^2e^{-(\pi\sigma u)^2}$.

**GLT-TR-004.** *The rule.* For even $n\ge2$ interpolate at
$u_j=(1+\cos(\pi j/n))/2$, $0\le j\le n$, by Chebyshev polynomials
$T_i(2u-1)$ and integrate. The mean of $T_i$ over the interval is
$1/(1-i^2)$ for even $i$ and zero for odd $i$, so the weights are
$\epsilon_j[1-\sum_{i=1}^{n/2}\delta_i\cos(2\pi ij/n)/(4i^2-1)]/n$ with
$\delta_i=2$ except $\delta_{n/2}=1$, and $\epsilon_j=1$ except
$\epsilon_0=\epsilon_n=1/2$. Each bracket is at least
$1-\sum_i\delta_i/(4i^2-1)=n/(n^2-1)>0$ by telescoping. The rule $Q_n$ is
exact through degree $n$, in particular its weights add up to one. Hence
$|Q_n(g)|$ and $|\int_0^1g\,\mathrm{d}u|$ are at most the maximum of $|g|$.

*Analytic continuation.* For real taps $f$ continues to an entire function,
the product of $\sum_nd_ne^{-\mathrm i n\pi hu}$, the same sum with the opposite
sign in the exponent, and the Gaussian. Take the ellipse with foci 0 and 1
whose image under $u\mapsto2u-1$ has semiaxis sum $\varrho>1$. There
$|\Im u|\le(\varrho-1/\varrho)/4$. With
$\lambda=\pi(\varrho-1/\varrho)/4$ each of the two sums is at most
$\sum_n|d_n|e^{|n|h\lambda}$, and the Gaussian at most $e^{(\sigma\lambda)^2}$.
Let $M_\varrho$ be the product of the bounds. Put $2u-1=(w+1/w)/2$. The
Chebyshev coefficients $a_i$ of $f$, $i\ge1$, are twice the Laurent
coefficients in $w$, and Cauchy's estimate on $|w|=\varrho$ gives
$|a_i|\le2M_\varrho\varrho^{-i}$. The series converges uniformly on the
interval. Only degrees above $n$ contribute to the error, each at most
$2|a_i|$. Summing the geometric series:

<a id="glt-eq-109"></a>
**Equation `GLT-EQ-109`**

$$
\left|\int_0^1f(u)\,\mathrm{d}u-Q_n(f)\right|
\le\frac{4M_\varrho\,\varrho^{-n}}{\varrho-1},\qquad
M_\varrho=\Bigl(\sum_n|d_n|e^{|n|h\lambda}\Bigr)^2e^{(\sigma\lambda)^2},\qquad
\lambda=\frac{\pi}{4}\Bigl(\varrho-\frac1\varrho\Bigr).
$$

This holds for every $\varrho>1$, so the smallest value of any finite set may
be used. If taps of total magnitude $\delta$ are dropped before integration,
$\bigl||x|^2-|x'|^2\bigr|\le|x-x'|(|x|+|x'|)$ bounds the change of $f$ by
$\delta(2\sum_n|d_n|+\delta)$. Both charges carry the factor
$2\sigma\sqrt\pi$.
