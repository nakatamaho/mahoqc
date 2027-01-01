# Two-center integrals of the point-charge model

M14, part A, proposed on 2027-01-01 by an AI agent, reviewed and judged by AI agents and accepted by the owner on that day. Repulsion integrals $(\mu\nu|\lambda\kappa)$ with $\mu,\nu$ on atom $A$ and $\lambda,\kappa$ on atom $B$ for s and p functions, in the model of [Dewar and Thiel (1977b)](../../references/bibliography.md#dewar-thiel-1977b) with one integral replaced as stated by [Thiel and Voityuk (1992)](../../references/bibliography.md#thiel-voityuk-1992). See the [derivation](../../derivations/nddo/two-center-integrals.md) and the [notes](../../notes/nddo/m14-pm6-notes.md).

All quantities are in one consistent set of atomic units, $e^2/4\pi\epsilon_0=1$. Which bohr and which hartree are meant is said in [`pm6.md`](pm6.md#units).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`NDI-EQ-001`](#ndi-eq-001) | Charges of the distributions | [`NDI-EQ-001`](#ndi-eq-001) |
| [`NDI-EQ-002`](#ndi-eq-002) | Separation of the dipole | [`NDI-EQ-002`](#ndi-eq-002) |
| [`NDI-EQ-003`](#ndi-eq-003) | Separation of the quadrupole | [`NDI-EQ-003`](#ndi-eq-003) |
| [`NDI-EQ-004`](#ndi-eq-004) | Integral as a sum over charges | [`NDI-EQ-004`](#ndi-eq-004) |
| [`NDI-EQ-005`](#ndi-eq-005) | Additive term of the monopole | [`NDI-EQ-005`](#ndi-eq-005) |
| [`NDI-EQ-006`](#ndi-eq-006) | Condition for the dipole | [`NDI-EQ-006`](#ndi-eq-006) |
| [`NDI-EQ-007`](#ndi-eq-007) | Condition for the quadrupole | [`NDI-EQ-007`](#ndi-eq-007) |
| [`NDI-EQ-008`](#ndi-eq-008) | Existence and bound of the solutions | [`NDI-EQ-008`](#ndi-eq-008) |
| [`NDI-EQ-009`](#ndi-eq-009) | Integral fixed by rotation about the axis | [`NDI-EQ-009`](#ndi-eq-009) |
| [`NDI-EQ-010`](#ndi-eq-010) | Rotation of the integrals | [`NDI-EQ-010`](#ndi-eq-010) |
| [`NDI-EQ-011`](#ndi-eq-011) | Limit for large distance | [`NDI-EQ-011`](#ndi-eq-011) |

## Symbols

The [symbols of the overlap integrals](slater-overlap.md#symbols) and

| Symbol | Meaning |
| --- | --- |
| $l$ | Order of a multipole: 0, 1, 2 |
| $D_1^A$, $D_2^A$ | Charge separations of atom $A$; no density and no contraction coefficient |
| $\rho_0^A,\rho_1^A,\rho_2^A$ | Additive terms of atom $A$, lengths |
| $g_{\mathrm{ss}},g_{\mathrm{sp}},g_{\mathrm{pp}},g_{\mathrm p2},h_{\mathrm{sp}},h_{\mathrm{pp}}$ | One-center integrals of an atom ([`NDO-EQ-008`](nddo.md#ndo-eq-008)) |
| $O$ | Matrix with the local axes as rows, $O_{3\iota}=e_{\iota}$ |

## Charges

<a id="ndi-as-001"></a>**NDI-AS-001 (model).** The product of two functions on one atom acts on the other atom through its moments up to the quadrupole, each represented by point charges of total absolute value one. Nothing here is an integral over Slater functions; the exponents enter through the moments only.

With $\mathbf 1_{\iota}$ the unit vector of a local axis, the products have the charges

<a id="ndi-eq-001"></a>
**Equation `NDI-EQ-001`**

$$
\begin{aligned}
\mathrm{ss}:&\quad l=0:\ 1\text{ at }\mathbf 0;\\
\mathrm sp_{\iota}:&\quad l=1:\ \pm\tfrac12\text{ at }\pm D_1\mathbf 1_{\iota};\\
p_{\iota}p_{\iota}:&\quad l=0:\ 1\text{ at }\mathbf 0;\qquad l=2:\ \tfrac14\text{ at }\pm2D_2\mathbf 1_{\iota},\ -\tfrac12\text{ at }\mathbf 0;\\
p_{\iota}p_{\iota'}:&\quad l=2:\ \tfrac14\text{ at }\pm D_2(\mathbf 1_{\iota}+\mathbf 1_{\iota'}),\ -\tfrac14\text{ at }\pm D_2(\mathbf 1_{\iota}-\mathbf 1_{\iota'}),\quad\iota\ne\iota' .
\end{aligned}
$$

The separations reproduce the moments of the Slater functions, for s and p functions with any two quantum numbers:

<a id="ndi-eq-002"></a>
**Equation `NDI-EQ-002`**

$$
D_1=\frac{1}{\sqrt3}\frac{(2\zeta_{\mathrm s})^{n_{\mathrm s}+1/2}(2\zeta_{\mathrm p})^{n_{\mathrm p}+1/2}}{\sqrt{(2n_{\mathrm s})!(2n_{\mathrm p})!}}\frac{(n_{\mathrm s}+n_{\mathrm p}+1)!}{(\zeta_{\mathrm s}+\zeta_{\mathrm p})^{n_{\mathrm s}+n_{\mathrm p}+2}} .
$$

<a id="ndi-eq-003"></a>
**Equation `NDI-EQ-003`**

$$
D_2=\frac{1}{\zeta_{\mathrm p}}\sqrt{\frac{(2n_{\mathrm p}+1)(2n_{\mathrm p}+2)}{20}} .
$$

## Integrals in the local frame

The charges $x_i$ of order $l_i$ at $\mathbf v_i$ belong to $\mu\nu$, the charges $x_j$ of order $l_j$ at $\mathbf v_j$ to $\lambda\kappa$:

<a id="ndi-eq-004"></a>
**Equation `NDI-EQ-004`**

$$
(\mu\nu|\lambda\kappa)=\sum_{i\in\mu\nu}\sum_{j\in\lambda\kappa}\frac{x_ix_j}{\sqrt{|\mathbf v_j+R\mathbf 1_z-\mathbf v_i|^2+(\rho_{l_i}^A+\rho_{l_j}^B)^2}}\qquad\text{except }(p_xp_y|p_xp_y).
$$

Of the 100 integrals over pairs 34 are not zero. In particular $(\mathrm{ss}|\mathrm{ss})=[R^2+(\rho_0^A+\rho_0^B)^2]^{-1/2}$.

## Additive terms

They are fixed by the one-center integrals of the atom: [`NDI-EQ-004`](#ndi-eq-004) for an atom with itself at $R=0$ must give $g_{\mathrm{ss}}$, $h_{\mathrm{sp}}=(\mathrm sp_{\iota}|\mathrm sp_{\iota})$ and $h_{\mathrm{pp}}=(p_{\iota}p_{\iota'}|p_{\iota}p_{\iota'})$ for the orders 0, 1 and 2.

<a id="ndi-eq-005"></a>
**Equation `NDI-EQ-005`**

$$
\rho_0=\frac{1}{2g_{\mathrm{ss}}} .
$$

<a id="ndi-eq-006"></a>
**Equation `NDI-EQ-006`**

$$
h_{\mathrm{sp}}=\frac14\Bigl(\frac1{\rho_1}-\frac1{s_1}\Bigr)=\frac{D_1^2}{4\rho_1s_1(\rho_1+s_1)},\qquad s_1=\sqrt{\rho_1^2+D_1^2} .
$$

<a id="ndi-eq-007"></a>
**Equation `NDI-EQ-007`**

$$
h_{\mathrm{pp}}=\frac18\Bigl(\frac1{\rho_2}-\frac2{s_1}+\frac1{s_2}\Bigr)=\frac{D_2^4(\rho_2+s_1+s_2)}{4\rho_2s_1s_2(\rho_2+s_1)(s_1+s_2)(\rho_2+s_2)},\qquad s_k=\sqrt{\rho_2^2+kD_2^2} .
$$

The right-hand forms have no subtraction. Both right-hand sides fall strictly from $\infty$ to 0 for $\rho\in(0,\infty)$. So

<a id="ndi-eq-008"></a>
**Equation `NDI-EQ-008`**

$$
h>0\iff\text{exactly one solution exists},\qquad \rho_1\le\frac12\Bigl(\frac{D_1^2}{h_{\mathrm{sp}}}\Bigr)^{1/3},\qquad\rho_2\le\frac12\Bigl(\frac{3D_2^4}{h_{\mathrm{pp}}}\Bigr)^{1/5} .
$$

**For $h_{\mathrm{pp}}\le0$ the model has no additive term $\rho_2$.** This happens with the PM6 parameters of 16 elements, fluorine among them ([open point 1](../../notes/nddo/m14-pm6-notes.md#open-1)). PM3 and PM6 use the smallest value of $h_{\mathrm{pp}}$ of [`MND-EQ-003`](mndo-am1-pm3.md#mnd-eq-003), which is inferred from printed results.

## The replaced integral

<a id="ndi-eq-009"></a>
**Equation `NDI-EQ-009`**

$$
(p_xp_y|p_xp_y)=\tfrac12\bigl[(p_xp_x|p_xp_x)-(p_xp_x|p_yp_y)\bigr] .
$$

The square charges of [`NDI-EQ-001`](#ndi-eq-001) are not used for it. With them the energy would depend on the choice of the local $x$ and $y$ axes.

## Molecular frame

<a id="ndi-eq-010"></a>
**Equation `NDI-EQ-010`**

$$
(\mu\nu|\lambda\kappa)=\sum_{\mu'\nu'\lambda'\kappa'}T_{\mu'\mu}T_{\nu'\nu}T_{\lambda'\lambda}T_{\kappa'\kappa}(\mu'\nu'|\lambda'\kappa')_{\mathrm{local}},\qquad T=\begin{pmatrix}1&0\\0&O\end{pmatrix} .
$$

$O$ is orthogonal with third row $\mathbf e$. The first two rows are free, and a reflection is allowed.

## Large distance

<a id="ndi-eq-011"></a>
**Equation `NDI-EQ-011`**

$$
(\mu\nu|\lambda\kappa)\to\sum_{ll'}\frac{c_{ll'}}{R^{l+l'+1}},
$$

each order $l,l'$ with the coefficient $c_{ll'}$ of the electrostatic interaction of the exact moments of the two products ([table](../../derivations/nddo/two-center-integrals.md#large-distance)). The corrections of one order are smaller by $R^{-2}$.
