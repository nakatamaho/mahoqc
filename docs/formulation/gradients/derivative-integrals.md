# Nuclear derivatives of the molecular integrals

**Status: normative (M5 part A; accepted on 2026-12-17).** This document
defines the first derivatives of the [M2 integrals](../integrals/molecular-integrals.md)
with respect to the Cartesian coordinates of the nuclei, by raising and
lowering the angular momentum on the M2 McMurchie–Davidson route (owner
decision 3 of 2026-12-11). Notation follows
[`notation.md`](../notation.md#nuclear-derivatives-optimization-and-frequencies-proposed);
all quantities are in Hartree atomic units. The derivation is
[`derivative-integrals.md`](../../derivations/gradients/derivative-integrals.md);
design and verification are in [`gradients.md`](../../design/gradients.md)
and [`gradients.md`](../../verification/gradients.md).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`DRV-EQ-001`](#drv-eq-001) | Center derivative of a primitive Cartesian Gaussian | [`DRV-EQ-001`](#drv-eq-001) |
| [`DRV-EQ-002`](#drv-eq-002) | Nuclear derivative of a basis function | [`DRV-EQ-002`](#drv-eq-002) |
| [`DRV-EQ-003`](#drv-eq-003) | Derivative overlap and kinetic-energy matrices | [`DRV-EQ-003`](#drv-eq-003) |
| [`DRV-EQ-004`](#drv-eq-004) | Primitive integral differentiated at one Gaussian center | [`DRV-EQ-004`](#drv-eq-004) |
| [`DRV-EQ-005`](#drv-eq-005) | Derivative nuclear-attraction matrix | [`DRV-EQ-005`](#drv-eq-005) |
| [`DRV-EQ-006`](#drv-eq-006) | Operator-center derivative of a primitive attraction integral | [`DRV-EQ-006`](#drv-eq-006) |
| [`DRV-EQ-007`](#drv-eq-007) | Derivative electron-repulsion integrals | [`DRV-EQ-007`](#drv-eq-007) |
| [`DRV-EQ-008`](#drv-eq-008) | Translational sum rules | [`DRV-EQ-008`](#drv-eq-008) |

## Assumptions

The assumptions of M2 apply ([`INT-AS-001`](../integrals/molecular-integrals.md#int-as-001)
to [`INT-AS-003`](../integrals/molecular-integrals.md#int-as-003)), together
with [`DRV-AS-001`](../../derivations/gradients/derivative-integrals.md#drv-as-001)
(each shell moves rigidly with its nucleus; coefficients, normalization and
$\mathsf U^{(\ell)}$ are position independent) and
[`DRV-AS-002`](../../derivations/gradients/derivative-integrals.md#drv-as-002)
(the nuclear attraction is the only operator that depends on the nuclei).

## Definitions

$\iota\in\{x,y,z\}$ is a Cartesian direction and $\mathbf 1_{\iota}$ the
power triple with one in position $\iota$ and zeros elsewhere. $A_{\mu}$ is
the nucleus carrying the shell of basis function $\phi_{\mu}$. For any
matrix or integral $O$ that depends on the nuclear positions,
$O^{(A\iota)}\equiv\partial O/\partial R_{A,\iota}$. A primitive with a
negative power is zero.

## Basis functions

<a id="drv-eq-001"></a>
**Equation `DRV-EQ-001`**

$$
\frac{\partial G_{\mathbf a}(\mathbf r;\xi_a,\mathbf R_a)}{\partial R_{a,\iota}}=2\xi_a G_{\mathbf a+\mathbf 1_{\iota}}(\mathbf r;\xi_a,\mathbf R_a)-a_{\iota}G_{\mathbf a-\mathbf 1_{\iota}}(\mathbf r;\xi_a,\mathbf R_a).
$$

Let $\phi^{[\iota]}_{\mu}$ be the function obtained from $\phi_{\mu}$ by
replacing each Cartesian primitive with its derivative
[`DRV-EQ-001`](#drv-eq-001), keeping all contraction, normalization and
solid-harmonic coefficients of $\phi_{\mu}$:

<a id="drv-eq-002"></a>
**Equation `DRV-EQ-002`**

$$
\frac{\partial\phi_{\mu}}{\partial R_{A,\iota}}=\delta_{AA_{\mu}}\phi^{[\iota]}_{\mu}.
$$

The raised and lowered primitives are Cartesian of degree $\ell\pm1$; they
are not re-expanded in solid harmonics.

## Overlap and kinetic energy

With $\hat O$ the identity (overlap, [`OVL-EQ-001`](../integrals/molecular-integrals.md#ovl-eq-001))
or $-\tfrac12\nabla^{2}$ (kinetic energy, [`KIN-EQ-001`](../integrals/molecular-integrals.md#kin-eq-001)),

<a id="drv-eq-003"></a>
**Equation `DRV-EQ-003`**

$$
O^{(A\iota)}_{\mu\nu}=\delta_{AA_{\mu}}\int\phi^{[\iota]}_{\mu}\hat O\phi_{\nu}\mathrm{d}\mathbf r+\delta_{AA_{\nu}}\int\phi_{\mu}\hat O\phi^{[\iota]}_{\nu}\mathrm{d}\mathbf r,\qquad O\in\{S,T\}.
$$

Each term is a sum over primitive pairs, by
[`GBS-EQ-020`](../basis/gaussian-basis.md#gbs-eq-020) and
[`GBS-EQ-016`](../basis/gaussian-basis.md#gbs-eq-016) applied to the
original index of $\phi_{\mu}$, of primitive integrals differentiated at one
center. For any M2 primitive integral $[\ldots\mathbf a\ldots]$ that is
linear in $G_a$ (overlap, kinetic energy, the basis-function part of
attraction, repulsion) and whose operator does not depend on $\mathbf R_a$,

<a id="drv-eq-004"></a>
**Equation `DRV-EQ-004`**

$$
\frac{\partial}{\partial R_{a,\iota}}[\ldots\mathbf a\ldots]=2\xi_a[\ldots\mathbf a+\mathbf 1_{\iota}\ldots]-a_{\iota}[\ldots\mathbf a-\mathbf 1_{\iota}\ldots],
$$

where both right-hand integrals are evaluated by the unchanged M2 equations
[`OVL-EQ-003`](../integrals/molecular-integrals.md#ovl-eq-003),
[`KIN-EQ-003`](../integrals/molecular-integrals.md#kin-eq-003),
[`NAI-EQ-002`](../integrals/molecular-integrals.md#nai-eq-002) or
[`ERI-EQ-004`](../integrals/molecular-integrals.md#eri-eq-004) at the shifted
power triple. In [`NAI-EQ-002`](../integrals/molecular-integrals.md#nai-eq-002)
this holds term by term in $C$ because $\mathbf R_C$ is held fixed.

## Nuclear attraction

Write $V=\sum_{C}V^{[C]}$ with $V^{[C]}_{\mu\nu}=-Z_C\int\phi_{\mu}\phi_{\nu}\lVert\mathbf r-\mathbf R_C\rVert^{-1}\mathrm{d}\mathbf r$.
A displacement of nucleus $A$ acts on the two functions and, for $C=A$, on
the operator:

<a id="drv-eq-005"></a>
**Equation `DRV-EQ-005`**

$$
V^{(A\iota)}_{\mu\nu}=\sum_{C}\left(\delta_{AA_{\mu}}\langle\phi^{[\iota]}_{\mu}\vert\hat V^{[C]}\vert\phi_{\nu}\rangle+\delta_{AA_{\nu}}\langle\phi_{\mu}\vert\hat V^{[C]}\vert\phi^{[\iota]}_{\nu}\rangle\right)+\frac{\partial V^{[A]}_{\mu\nu}}{\partial R_{A,\iota}}\bigg\vert_{\phi\ \mathrm{fixed}}.
$$

The last, operator-center, term is evaluated per primitive pair from the
Hermite Coulomb integrals of [`HER-EQ-010`](../integrals/molecular-integrals.md#her-eq-010)
to [`HER-EQ-013`](../integrals/molecular-integrals.md#her-eq-013), with
$\mathbf X_{PC}=\mathbf P-\mathbf R_C$ and $(tuv)+\mathbf 1_{\iota}$ the
Hermite triple with index $\iota$ raised by one:

<a id="drv-eq-006"></a>
**Equation `DRV-EQ-006`**

$$
\frac{\partial}{\partial R_{C,\iota}}\left(-Z_C\int\frac{G_aG_b}{\lVert\mathbf r-\mathbf R_C\rVert}\mathrm{d}\mathbf r\right)=\frac{2\pi}{\zeta}Z_C\sum_{t=0}^{a_x+b_x}\sum_{u=0}^{a_y+b_y}\sum_{v=0}^{a_z+b_z}E^{\mathbf a\mathbf b}_{tuv}\mathcal R^{(0)}_{(tuv)+\mathbf 1_{\iota}}(\zeta,\mathbf X_{PC}).
$$

It needs the Boys function to order $\ell_a+\ell_b+1$. The formula holds
also when $\mathbf R_C$ coincides with $\mathbf P$ or with a Gaussian center.

## Electron repulsion

<a id="drv-eq-007"></a>
**Equation `DRV-EQ-007`**

$$
(\mu\nu\vert\lambda\kappa)^{(A\iota)}=\delta_{AA_{\mu}}(\mu^{[\iota]}\nu\vert\lambda\kappa)+\delta_{AA_{\nu}}(\mu\nu^{[\iota]}\vert\lambda\kappa)+\delta_{AA_{\lambda}}(\mu\nu\vert\lambda^{[\iota]}\kappa)+\delta_{AA_{\kappa}}(\mu\nu\vert\lambda\kappa^{[\iota]}),
$$

where $\mu^{[\iota]}$ stands for $\phi^{[\iota]}_{\mu}$ in
[`ERI-EQ-001`](../integrals/molecular-integrals.md#eri-eq-001). Each term is
evaluated by [`DRV-EQ-004`](#drv-eq-004) with
[`ERI-EQ-004`](../integrals/molecular-integrals.md#eri-eq-004); the Boys
function is needed to order $\ell_a+\ell_b+\ell_c+\ell_d+1$.

## Translational sum rules

For every direction $\iota$ and every AO index combination,

<a id="drv-eq-008"></a>
**Equation `DRV-EQ-008`**

$$
\sum_{A=1}^{N_{\mathrm{nuc}}}S^{(A\iota)}_{\mu\nu}=\sum_{A=1}^{N_{\mathrm{nuc}}}T^{(A\iota)}_{\mu\nu}=\sum_{A=1}^{N_{\mathrm{nuc}}}V^{(A\iota)}_{\mu\nu}=\sum_{A=1}^{N_{\mathrm{nuc}}}(\mu\nu\vert\lambda\kappa)^{(A\iota)}=0 .
$$

The attraction rule holds separately for each $V^{[C]}$. These identities
are consequences ([`DRV-EQ-107`](../../derivations/gradients/derivative-integrals.md#drv-eq-107)),
used as checks; M5 does not use them to replace the evaluation of any
center derivative.

## Scope

All angular momenta of M2; Cartesian and solid-harmonic functions; no
screening. Second derivatives of integrals (analytic Hessian) are out of
scope by owner decision.
