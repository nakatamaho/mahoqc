# Derivation of the nuclear derivatives of the M2 integrals

M5 part A, independent derivation for review. Use the
[notation](../../formulation/notation.md#nuclear-derivatives-optimization-and-frequencies-proposed),
the [working notes](../../notes/gradients/m5-gradients-notes.md) and the
normative [specification](../../formulation/gradients/derivative-integrals.md).
The integrals are those of [M2](../../formulation/integrals/molecular-integrals.md)
over the functions of [`gaussian-basis.md`](../../formulation/basis/gaussian-basis.md).
Intermediate identities have their own anchors.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`DRV-EQ-101`](#drv-eq-101) | Derivative of a one-dimensional Cartesian factor | [`DRV-EQ-101`](#drv-eq-101) |
| [`DRV-EQ-102`](#drv-eq-102) | Center derivative equals minus the electron-coordinate derivative | [`DRV-EQ-102`](#drv-eq-102) |
| [`DRV-EQ-103`](#drv-eq-103) | Derivative of a basis function attached to a nucleus | [`DRV-EQ-103`](#drv-eq-103) |
| [`DRV-EQ-104`](#drv-eq-104) | Chain rule for a two-function integral | [`DRV-EQ-104`](#drv-eq-104) |
| [`DRV-EQ-105`](#drv-eq-105) | Derivative of a Hermite Coulomb integral with respect to its displacement | [`DRV-EQ-105`](#drv-eq-105) |
| [`DRV-EQ-106`](#drv-eq-106) | Operator-center derivative of a primitive attraction integral | [`DRV-EQ-106`](#drv-eq-106) |
| [`DRV-EQ-107`](#drv-eq-107) | Translational invariance of a primitive integral | [`DRV-EQ-107`](#drv-eq-107) |
| [`DRV-EQ-108`](#drv-eq-108) | Sum rule for one-dimensional overlap derivatives | [`DRV-EQ-108`](#drv-eq-108) |

<a id="assumptions"></a>
## Assumptions

- <a id="drv-as-001"></a>**`DRV-AS-001` (functions follow nuclei).** Every
  shell is centered on a nucleus and moves rigidly with it. Exponents,
  contraction coefficients, the normalization constants of
  [`GBS-EQ-005`](../../formulation/basis/gaussian-basis.md#gbs-eq-005) to
  [`GBS-EQ-007`](../../formulation/basis/gaussian-basis.md#gbs-eq-007) and
  the solid-harmonic matrix $\mathsf U^{(\ell)}$ do not depend on any
  position. This is the choice of "orbital following" discussed by Pulay
  (1969), p. 199; floating functions are not considered.
- <a id="drv-as-002"></a>**`DRV-AS-002` (operator centers).** The only
  position-dependent operator is the attraction of the point nuclei of
  [`NAI-EQ-001`](../../formulation/integrals/molecular-integrals.md#nai-eq-001).
  The kinetic-energy operator and $1/r_{12}$ do not depend on the nuclei.

The integrals converge for every position ([`INT-AS-001`](../../formulation/integrals/molecular-integrals.md#int-as-001)),
and their integrands are smooth in the centers with integrable majorants
uniformly on compact sets of positions, so differentiation under the
integral sign is permitted.

## Primitive Gaussians

For the $x$ factor of [`GBS-EQ-001`](../../formulation/basis/gaussian-basis.md#gbs-eq-001)
write $w=x-R_{a,x}$, so $G^{x}_{a}=w^{a_x}\exp(-\xi_a w^{2})$ and
$\partial w/\partial R_{a,x}=-1$. The product rule gives a term from the
power and a term from the exponential:

<a id="drv-eq-101"></a>
**Equation `DRV-EQ-101`**

$$
\frac{\partial G^{x}_{a}}{\partial R_{a,x}} = -a_x w^{a_x-1}e^{-\xi_a w^{2}}+2\xi_a w^{a_x+1}e^{-\xi_a w^{2}} = 2\xi_a G^{x}_{a_x+1}-a_x G^{x}_{a_x-1}.
$$

The term with $a_x-1$ is absent for $a_x=0$, because its factor $a_x$
vanishes. The $y$ and $z$ factors do not depend on $R_{a,x}$, which gives
the three-dimensional rule [`DRV-EQ-001`](../../formulation/gradients/derivative-integrals.md#drv-eq-001)
with $\mathbf a\pm\mathbf 1_{\iota}$. The derivative raises or lowers the
total degree by one and keeps exponent and center; compare MEST Eq. (9.2.5),
p. 340. Because $G_a$ depends on $\mathbf r$ and $\mathbf R_a$ only through
their difference,

<a id="drv-eq-102"></a>
**Equation `DRV-EQ-102`**

$$
\frac{\partial G_{\mathbf a}(\mathbf r;\xi,\mathbf R_a)}{\partial R_{a,\iota}}=-\frac{\partial G_{\mathbf a}(\mathbf r;\xi,\mathbf R_a)}{\partial r_{\iota}} .
$$

## Contracted and solid-harmonic functions

A basis function $\phi_{\mu}$ is a fixed linear combination of the
Cartesian primitives of one shell: contraction by
[`GBS-EQ-019`](../../formulation/basis/gaussian-basis.md#gbs-eq-019) and,
for solid harmonics, the matrix $\mathsf U^{(\ell)}$ of
[`GBS-EQ-015`](../../formulation/basis/gaussian-basis.md#gbs-eq-015). Under
[`DRV-AS-001`](#drv-as-001) these coefficients are constants, so
differentiation acts on each primitive. Let $A_{\mu}$ denote the nucleus
carrying the shell of $\phi_{\mu}$, and let $\phi^{[\iota]}_{\mu}$ be the
function obtained by replacing every Cartesian primitive of $\phi_{\mu}$ by
its derivative [`DRV-EQ-001`](../../formulation/gradients/derivative-integrals.md#drv-eq-001),
with the same coefficients. Then, for a nucleus $A$,

<a id="drv-eq-103"></a>
**Equation `DRV-EQ-103`**

$$
\frac{\partial\phi_{\mu}}{\partial R_{A,\iota}}=\delta_{AA_{\mu}}\phi^{[\iota]}_{\mu}.
$$

The function $\phi^{[\iota]}_{\mu}$ is a combination of Cartesian
primitives of degrees $\ell+1$ and $\ell-1$. The coefficients of
$\mathsf U^{(\ell)}$ act on the original degree-$\ell$ index; the raised and
lowered primitives are kept Cartesian and are never re-expanded in solid
harmonics of degree $\ell\pm1$. This is valid because
$\mathsf U^{(\ell)}$ does not depend on the center.

## One-electron integrals

For any operator $\hat O$ that does not depend on the nuclei
(overlap: identity; kinetic energy: $-\tfrac12\nabla^{2}$), the matrix
element $O_{\mu\nu}=\int\phi_{\mu}\hat O\phi_{\nu} \mathrm{d}\mathbf r$
depends on the nuclei only through the two functions. Differentiating under
the integral sign with [`DRV-EQ-103`](#drv-eq-103):

<a id="drv-eq-104"></a>
**Equation `DRV-EQ-104`**

$$
\frac{\partial O_{\mu\nu}}{\partial R_{A,\iota}}=\delta_{AA_{\mu}}\int\phi^{[\iota]}_{\mu}\hat O\phi_{\nu} \mathrm{d}\mathbf r+\delta_{AA_{\nu}}\int\phi_{\mu}\hat O\phi^{[\iota]}_{\nu} \mathrm{d}\mathbf r .
$$

Expanding $\phi^{[\iota]}_{\mu}$ gives primitive integrals of exactly the
M2 types with one power triple raised or lowered, which
[`OVL-EQ-003`](../../formulation/integrals/molecular-integrals.md#ovl-eq-003)
and [`KIN-EQ-003`](../../formulation/integrals/molecular-integrals.md#kin-eq-003)
define for every power triple. This proves the overlap and kinetic parts of
[`DRV-EQ-003`](../../formulation/gradients/derivative-integrals.md#drv-eq-003)
and [`DRV-EQ-004`](../../formulation/gradients/derivative-integrals.md#drv-eq-004).
The coefficients for a raised index come from
[`HER-EQ-005`](../../formulation/integrals/molecular-integrals.md#her-eq-005)
one step further; the kinetic integral of a raised bra needs
$E^{a_x+1,b_x+2}_{0}$, two steps further in $b_x$.

When $A_{\mu}=A_{\nu}=A$, both terms of [`DRV-EQ-104`](#drv-eq-104) appear.
Their sum is the derivative of an integral whose two centers move together,
which is zero by [`DRV-EQ-107`](#drv-eq-107) below.

## Nuclear attraction and the operator-center term

Split the attraction of [`NAI-EQ-001`](../../formulation/integrals/molecular-integrals.md#nai-eq-001)
by nucleus, $V_{\mu\nu}=\sum_{C}V^{[C]}_{\mu\nu}$, with
$V^{[C]}_{\mu\nu}=-Z_C\int\phi_{\mu}\phi_{\nu}\lVert\mathbf r-\mathbf R_C\rVert^{-1} \mathrm{d}\mathbf r$.
A displacement of nucleus $A$ changes $V^{[C]}_{\mu\nu}$ through the two
functions, as in [`DRV-EQ-104`](#drv-eq-104), and in addition through the
operator when $C=A$. This gives the three terms of
[`DRV-EQ-005`](../../formulation/gradients/derivative-integrals.md#drv-eq-005).

For the operator term use the primitive form
[`NAI-EQ-002`](../../formulation/integrals/molecular-integrals.md#nai-eq-002).
Its only dependence on $\mathbf R_C$ is through the displacement
$\mathbf X_{PC}=\mathbf P-\mathbf R_C$; the coefficients $E^{\mathbf a\mathbf b}_{tuv}$
and $\mathbf P$ depend on $\mathbf R_a$, $\mathbf R_b$ only. The Hermite
Coulomb integrals are derivatives of $\mathcal R^{(0)}_{000}$ with respect to
the components of their displacement
([`HER-EQ-154`](../../derivations/integrals/one-electron-integrals.md#her-eq-154)),
so one more derivative raises the corresponding index. With
$\partial X_{PC,\iota}/\partial R_{C,\iota}=-1$,

<a id="drv-eq-105"></a>
**Equation `DRV-EQ-105`**

$$
\frac{\partial}{\partial R_{C,\iota}}\mathcal R^{(0)}_{tuv}(\zeta,\mathbf P-\mathbf R_C)=-\mathcal R^{(0)}_{(tuv)+\mathbf 1_{\iota}}(\zeta,\mathbf P-\mathbf R_C),
$$

where $(tuv)+\mathbf 1_{x}=(t+1,u,v)$ and likewise for $y$ and $z$.
Inserting into the $C$ term of [`NAI-EQ-002`](../../formulation/integrals/molecular-integrals.md#nai-eq-002),
the minus sign of the attraction and the minus sign of
[`DRV-EQ-105`](#drv-eq-105) cancel:

<a id="drv-eq-106"></a>
**Equation `DRV-EQ-106`**

$$
\frac{\partial}{\partial R_{C,\iota}}\left(-Z_C\int\frac{G_aG_b}{\lVert\mathbf r-\mathbf R_C\rVert}\mathrm{d}\mathbf r\right)=\frac{2\pi}{\zeta}Z_C\sum_{t,u,v}E^{\mathbf a\mathbf b}_{tuv}\mathcal R^{(0)}_{(tuv)+\mathbf 1_{\iota}}(\zeta,\mathbf X_{PC}).
$$

This is [`DRV-EQ-006`](../../formulation/gradients/derivative-integrals.md#drv-eq-006).
Hermite indices up to $\ell_a+\ell_b+1$ occur, so the Boys function is
needed to order $\ell_a+\ell_b+1$ by
[`HER-EQ-010`](../../formulation/integrals/molecular-integrals.md#her-eq-010)
to [`HER-EQ-013`](../../formulation/integrals/molecular-integrals.md#her-eq-013).
The derivative is finite when $\mathbf R_C$ coincides with $\mathbf P$ or a
Gaussian center: it is a component of the electric field of a smooth charge
distribution. Compare MEST Eqs. (9.9.1) and (9.9.7), pp. 373–374, which
express field integrals by higher Hermite indices, and in particular
Eq. (9.9.10), p. 374, which writes the differentiated Hermite Coulomb
integrals with raised Hermite indices and the sign $(-1)^{e+f+g}$; the sign
of [`DRV-EQ-106`](#drv-eq-106) agrees with it and follows from
[`DRV-EQ-105`](#drv-eq-105).

## Electron-repulsion integrals

The integral [`ERI-EQ-001`](../../formulation/integrals/molecular-integrals.md#eri-eq-001)
contains four functions and an operator independent of the nuclei.
[`DRV-EQ-103`](#drv-eq-103) applied to each function, as in
[`DRV-EQ-104`](#drv-eq-104), gives the four terms of
[`DRV-EQ-007`](../../formulation/gradients/derivative-integrals.md#drv-eq-007),
each a sum of M2 primitive integrals [`ERI-EQ-004`](../../formulation/integrals/molecular-integrals.md#eri-eq-004)
with one power triple raised or lowered. The Boys order needed is the sum of
the four angular momenta plus one.

<a id="translational-invariance"></a>
## Translational invariance

Translate every center of a primitive integral, including the operator
center of an attraction integral, by $\tau\mathbf e_{\iota}$. The change of
integration variables $\mathbf r\to\mathbf r+\tau\mathbf e_{\iota}$ (for
both electrons in a repulsion integral) shows that the value does not
change. Differentiating at $\tau=0$ for an integral $I$ with centers
$\mathbf R_{c}$, $c$ running over its Gaussians and operator centers:

<a id="drv-eq-107"></a>
**Equation `DRV-EQ-107`**

$$
\sum_{c}\frac{\partial I}{\partial R_{c,\iota}}=0 .
$$

Compare MEST Eq. (9.3.4), p. 345, and Eq. (9.3.14), p. 346. Summing over the nuclei
that carry the centers gives the AO sum rules of
[`DRV-EQ-008`](../../formulation/gradients/derivative-integrals.md#drv-eq-008),
separately for the overlap, kinetic, attraction (per nucleus $C$, and hence
in total) and repulsion matrices. For the overlap the rule can also be
checked directly. For $a_x=b_x=0$ the one-dimensional overlap is
$\Xi^{x}_{ab}\sqrt{\pi/\zeta}$ ([`OVL-EQ-002`](../../formulation/integrals/molecular-integrals.md#ovl-eq-002)),
a function of $X_{ab}$ alone, and with
[`DRV-EQ-101`](#drv-eq-101) the two center derivatives become

<a id="drv-eq-108"></a>
**Equation `DRV-EQ-108`**

$$
2\xi_a s^{x}_{10}+2\xi_b s^{x}_{01}=2\left(\xi_aX_{Pa}+\xi_bX_{Pb}\right)s^{x}_{00}=0,
$$

because $\xi_aX_{Pa}+\xi_bX_{Pb}=\zeta P_x-\xi_aR_{a,x}-\xi_bR_{b,x}=0$
by [`GPT-EQ-002`](../../formulation/integrals/molecular-integrals.md#gpt-eq-002),
and $s^{x}_{10}=X_{Pa}s^{x}_{00}$, $s^{x}_{01}=X_{Pb}s^{x}_{00}$ by
[`HER-EQ-005`](../../formulation/integrals/molecular-integrals.md#her-eq-005)
and [`HER-EQ-006`](../../formulation/integrals/molecular-integrals.md#her-eq-006).

The sum rules are consequences of the formulation, not computational
shortcuts: M5 evaluates every center derivative explicitly (see the
[design](../../design/gradients.md#derivative-integrals)), so that the rules
remain independent checks.

<a id="symbolic-verification"></a>
## Symbolic verification

The SymPy program [`verify_derivative_integrals.py`](../../../tools/symbolic/verify_derivative_integrals.py)
(M5 part A) verifies the transformations below with exact arithmetic.
Assumptions, stated in the program as well: real centers, electron
coordinate and integration variable; positive exponents; nonnegative
integer powers.

```text
DRV-TR-001

From: GBS-EQ-001
To: DRV-EQ-101, DRV-EQ-102
Using: DRV-AS-001
Assumptions: xi_a > 0; real x, R_a; 0 <= a_x <= 4
Verification: tools/symbolic/verify_derivative_integrals.py (exact)
```

```text
DRV-TR-002

From: HER-EQ-154, BOY-EQ-001 (integral form of F_0)
To: DRV-EQ-105, DRV-EQ-106
Using: NAI-EQ-002
Assumptions: varpi > 0, zeta > 0; real P, R_C, s; t + u + v <= 3
             (DRV-EQ-106 with symbolic coefficients for t + u + v <= 2)
Verification: tools/symbolic/verify_derivative_integrals.py (exact, on the
              integrand of the integral over s in [0, 1])
```

```text
DRV-TR-003

From: DRV-EQ-101, GPT-EQ-002, HER-EQ-005, HER-EQ-006
To: DRV-EQ-107, DRV-EQ-108 (one-dimensional overlap and kinetic factors)
Assumptions: xi_a, xi_b > 0; real R_a, R_b, x; a, b <= 3
Verification: tools/symbolic/verify_derivative_integrals.py (exact)
```
