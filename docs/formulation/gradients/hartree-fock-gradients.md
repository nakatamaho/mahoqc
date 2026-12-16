# Analytic Hartree–Fock nuclear gradients

**Status: normative (M5 part B; accepted on 2026-12-17).** This document
defines the first derivative of the [M3 Hartree–Fock energy](../scf/hartree-fock.md)
(RHF, UHF and ROHF, real orbitals, retained space of the canonical
orthogonalizer) with respect to the Cartesian coordinates of the nuclei.
Energies are in hartree, lengths in bohr and gradients in hartree per bohr.
Notation follows [`notation.md`](../notation.md#nuclear-derivatives-optimization-and-frequencies-proposed).
The derivative integrals are those of
[`derivative-integrals.md`](derivative-integrals.md). The derivation is
[`hartree-fock-gradients.md`](../../derivations/gradients/hartree-fock-gradients.md);
see also the [design](../../design/gradients.md) and the
[verification plan](../../verification/gradients.md).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`GRD-EQ-001`](#grd-eq-001) | Nuclear repulsion gradient | [`GRD-EQ-001`](#grd-eq-001) |
| [`GRD-EQ-002`](#grd-eq-002) | One- and two-electron integral-derivative terms | [`GRD-EQ-002`](#grd-eq-002) |
| [`GRD-EQ-003`](#grd-eq-003) | Energy-weighted density and overlap term | [`GRD-EQ-003`](#grd-eq-003) |
| [`GRD-EQ-004`](#grd-eq-004) | Retained-space complement term | [`GRD-EQ-004`](#grd-eq-004) |
| [`GRD-EQ-005`](#grd-eq-005) | Total gradient | [`GRD-EQ-005`](#grd-eq-005) |
| [`GRD-EQ-006`](#grd-eq-006) | Translational and rotational sum rules | [`GRD-EQ-006`](#grd-eq-006) |
| [`GRD-EQ-007`](#grd-eq-007) | Point-group covariance of the gradient | [`GRD-EQ-007`](#grd-eq-007) |

## Domain

The gradient is defined at a geometry where the M3 determinant is stationary
and the retained overlap index set is locally constant
([`GRD-AS-001`](../../derivations/gradients/hartree-fock-gradients.md#grd-as-001),
[`GRD-AS-002`](../../derivations/gradients/hartree-fock-gradients.md#grd-as-002)).
It is then the derivative of the energy of that branch. At a determinant that
satisfies [`SCF-EQ-005`](../scf/hartree-fock.md#scf-eq-005) but not exact
stationarity, the same expressions are evaluated; their error is first order
in the residual.

The densities are those of M3: $P^{\sigma}$ and $P$ of
[`UHF-EQ-001`](../scf/hartree-fock.md#uhf-eq-001) (RHF: $P^{\alpha}=P^{\beta}=P/2$;
ROHF: [`ROH-EQ-001`](../scf/hartree-fock.md#roh-eq-001)). $F^{\sigma}$ are the
physical spin Fock matrices $h+\mathcal J[P]-\mathcal K[P^{\sigma}]$ (RHF:
both equal $F$ of [`RHF-EQ-001`](../scf/hartree-fock.md#rhf-eq-001)); for
ROHF they are not replaced by the Roothaan operator $F_{\mathrm R}$. The
gradient of nucleus $A$ is $\mathbf g_A$ with components
$g_{A\iota}=\mathrm{d}E/\mathrm{d}R_{A,\iota}$.

## Terms

<a id="grd-eq-001"></a>
**Equation `GRD-EQ-001`**

$$
g^{\mathrm{nuc}}_{A\iota}=-\sum_{B\ne A}Z_AZ_B\frac{R_{A,\iota}-R_{B,\iota}}{R_{AB}^{3}} .
$$

With $h^{(A\iota)}=T^{(A\iota)}+V^{(A\iota)}$ from
[`DRV-EQ-003`](derivative-integrals.md#drv-eq-003) and
[`DRV-EQ-005`](derivative-integrals.md#drv-eq-005), and the repulsion
derivatives of [`DRV-EQ-007`](derivative-integrals.md#drv-eq-007),

<a id="grd-eq-002"></a>
**Equation `GRD-EQ-002`**

$$
g^{\mathrm{1e}}_{A\iota}=\sum_{\mu\nu}P_{\mu\nu}h^{(A\iota)}_{\mu\nu},\qquad g^{\mathrm{2e}}_{A\iota}=\frac12\sum_{\mu\nu\lambda\kappa}(\mu\nu\vert\lambda\kappa)^{(A\iota)}\Big[P_{\mu\nu}P_{\lambda\kappa}-\sum_{\sigma}P^{\sigma}_{\mu\lambda}P^{\sigma}_{\nu\kappa}\Big].
$$

The energy-weighted density $\Omega$ and the overlap term are

<a id="grd-eq-003"></a>
**Equation `GRD-EQ-003`**

$$
\Omega=\sum_{\sigma}P^{\sigma}F^{\sigma}P^{\sigma},\qquad g^{\mathrm{ovl}}_{A\iota}=-\sum_{\mu\nu}\Omega_{\mu\nu}S^{(A\iota)}_{\mu\nu}.
$$

For RHF, $\Omega=\tfrac12PFP$. $\Omega$ is symmetric and invariant under
rotations within each occupation class; it does not depend on how the
orbitals are canonicalized.

Let $\mathbf u_j$ be orthonormal eigenvectors of $S$ with eigenvalues $s_j$,
"ret" the retained and "drop" the dropped index sets of
[`SCF-EQ-002`](../scf/hartree-fock.md#scf-eq-002). The complement term is

<a id="grd-eq-004"></a>
**Equation `GRD-EQ-004`**

$$
g^{\mathrm{trunc}}_{A\iota}=2\sum_{\sigma}\sum_{j\in\mathrm{ret}}\sum_{j'\in\mathrm{drop}}\frac{\big(\mathbf u_{j'}^{T}S^{(A\iota)}\mathbf u_{j}\big)\big(\mathbf u_{j'}^{T}F^{\sigma}P^{\sigma}\mathbf u_{j}\big)}{s_{j}-s_{j'}} .
$$

It is zero when no overlap mode is dropped. Gradients of truncated retained
spaces are in scope through this term (owner decision D3 of 2026-12-13), as
long as the retained set stays locally constant and separated from the
dropped set; a change of the retained set is outside this formulation. For RHF the spin sum gives
$\mathbf u_{j'}^{T}FP\mathbf u_{j}$ times the same prefactor.

## Total gradient

<a id="grd-eq-005"></a>
**Equation `GRD-EQ-005`**

$$
g_{A\iota}=g^{\mathrm{nuc}}_{A\iota}+g^{\mathrm{1e}}_{A\iota}+g^{\mathrm{2e}}_{A\iota}+g^{\mathrm{ovl}}_{A\iota}+g^{\mathrm{trunc}}_{A\iota}.
$$

## Invariances

For every gradient of [`GRD-EQ-005`](#grd-eq-005) and any point $\mathbf o$,

<a id="grd-eq-006"></a>
**Equation `GRD-EQ-006`**

$$
\sum_{A=1}^{N_{\mathrm{nuc}}}\mathbf g_A=\mathbf 0,\qquad \sum_{A=1}^{N_{\mathrm{nuc}}}(\mathbf R_A-\mathbf o)\times\mathbf g_A=\mathbf 0 .
$$

The force sum vanishes for each of the five terms separately. The torque
sum vanishes for the total gradient when no overlap mode is dropped, and
with dropped modes for solid-harmonic shells; for Cartesian shells with
dropped modes it is not guaranteed. Both are exact identities of the
mathematics and are checks of an implementation, not constraints imposed on
it.

If the spin densities are invariant under the point-group element
$(Q_g,\pi_g)$ of [`SYM-EQ-001`](../symmetry/point-groups.md#sym-eq-001) at a
geometry fixed by it,

<a id="grd-eq-007"></a>
**Equation `GRD-EQ-007`**

$$
\mathbf g_{\pi_g(A)}=Q_g\mathbf g_A\qquad\text{for every nucleus }A .
$$

The gradient then lies in the totally symmetric subspace of nuclear
displacements. A determinant that breaks the spatial symmetry need not
satisfy [`GRD-EQ-007`](#grd-eq-007).
