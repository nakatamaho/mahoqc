# Harmonic vibrational frequencies

**Status: normative (M5 part D; accepted on 2026-12-17).** This document
defines the Cartesian Hessian by central differences of analytic gradients
(owner decision 4 of 2026-12-11), its mass weighting, the projection of
translations and rotations, and the harmonic frequencies and wavenumbers
(owner decision 6). Masses are those of the most abundant isotope unless
given in the input; the data source and its import are specified in the
[design](../../design/gradients.md#isotope-mass-data). Lengths are in bohr,
energies in hartree, masses in electron masses. The derivation is
[`harmonic-frequencies.md`](../../derivations/gradients/harmonic-frequencies.md).
IR intensities and thermochemistry are out of scope.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`FRQ-EQ-001`](#frq-eq-001) | Central-difference Hessian and its symmetric part | [`FRQ-EQ-001`](#frq-eq-001) |
| [`FRQ-EQ-002`](#frq-eq-002) | Masses and the mass-weighted Hessian | [`FRQ-EQ-002`](#frq-eq-002) |
| [`FRQ-EQ-003`](#frq-eq-003) | Mass-weighted external vectors and projector | [`FRQ-EQ-003`](#frq-eq-003) |
| [`FRQ-EQ-004`](#frq-eq-004) | Projected eigenproblem | [`FRQ-EQ-004`](#frq-eq-004) |
| [`FRQ-EQ-005`](#frq-eq-005) | Harmonic quanta and wavenumbers | [`FRQ-EQ-005`](#frq-eq-005) |

## Hessian

Let $\mathsf r_0$ be the reference geometry, $\mathbf e_k$ the unit vector of
stacked Cartesian coordinate $k$ (ordering of
[`OPT-EQ-001`](geometry-optimization.md#opt-eq-001)), $h>0$ the step in bohr
and $\mathsf g$ the analytic gradient of
[`GRD-EQ-005`](hartree-fock-gradients.md#grd-eq-005) on the same electronic
branch:

<a id="frq-eq-001"></a>
**Equation `FRQ-EQ-001`**

$$
\mathsf D_{jk}=\frac{g_j(\mathsf r_0+h\mathbf e_k)-g_j(\mathsf r_0-h\mathbf e_k)}{2h},\qquad \mathsf H=\tfrac12\big(\mathsf D+\mathsf D^{T}\big),\qquad a_{\mathsf H}=\tfrac12\max_{j,k}\lvert\mathsf D_{jk}-\mathsf D_{kj}\rvert .
$$

$\mathsf H$ is in hartree per bohr squared; $a_{\mathsf H}$ is a reported
diagnostic of the difference error.

M10, part E (proposed on 2026-12-27; in `mahoqc-frequencies` since 2026-12-29), applies the same equation to the second-order energy: $\mathsf g$ is then
[`RSP-EQ-020`](correlated-gradients.md#rsp-eq-020), and the energies of the branch checks are those named in
[energies and gradients along a path](correlated-paths.md). The equation and its ID do not change.

## Mass weighting

With $m_A$ the mass assigned to nucleus $A$ (by default the neutral-atom
mass of the most abundant isotope) in unified atomic mass units and
$m_e/\mathrm u$ the CODATA electron mass in those units
([`units-and-constants.md`](../../design/units-and-constants.md#adjusted-constants)),

<a id="frq-eq-002"></a>
**Equation `FRQ-EQ-002`**

$$
M_A=\frac{m_A}{m_e/\mathrm u},\qquad (\mathsf H_{\mathrm{mw}})_{A\iota,B\iota'}=\frac{\mathsf H_{A\iota,B\iota'}}{\sqrt{M_AM_B}} .
$$

The default $m_A$ is the mass of the neutral atom of the most abundant
isotope of the element (owner decision D4 of 2026-12-13; data in the
[design](../../design/gradients.md#isotope-mass-data)).

## Projection of translations and rotations

With $\mathbf R_{\mathrm{cm}}=\sum_AM_A\mathbf R_A/\sum_AM_A$, define per
nucleus

<a id="frq-eq-003"></a>
**Equation `FRQ-EQ-003`**

$$
(\mathsf t^{\mathrm{mw}}_{\iota})_A=\sqrt{M_A}\mathbf e_{\iota},\qquad (\mathsf w^{\mathrm{mw}}_{\iota})_A=\sqrt{M_A}\mathbf e_{\iota}\times(\mathbf R_A-\mathbf R_{\mathrm{cm}}),\qquad \Pi^{\mathrm{mw}}_{\mathrm{ext}}=\sum_{k=1}^{n_{\mathrm{ext}}}\mathsf z_k\mathsf z_k^{T},
$$

where $\mathsf z_1,\ldots,\mathsf z_{n_{\mathrm{ext}}}$ is an orthonormal
basis of the span of the six vectors and $n_{\mathrm{ext}}$ its dimension
(6 nonlinear, 5 linear, 3 for one nucleus). The span, and hence
$\Pi^{\mathrm{mw}}_{\mathrm{ext}}$ and the frequencies, do not depend on the
rotation origin; the center of mass is a convenient choice that makes the
translations orthogonal to the rotations, not generally the rotations to
one another
([`FRQ-EQ-105`](../../derivations/gradients/harmonic-frequencies.md#frq-eq-105)). Let $Z_{\mathrm{int}}$ hold an
orthonormal basis of the orthogonal complement, $n_{\mathrm{vib}}=3N_{\mathrm{nuc}}-n_{\mathrm{ext}}$
columns.

## Frequencies

<a id="frq-eq-004"></a>
**Equation `FRQ-EQ-004`**

$$
\big(Z_{\mathrm{int}}^{T}\mathsf H_{\mathrm{mw}}Z_{\mathrm{int}}\big)\mathbf c_k=\theta_k\mathbf c_k,\qquad \boldsymbol\ell_k=Z_{\mathrm{int}}\mathbf c_k,\qquad k=1,\ldots,n_{\mathrm{vib}},
$$

with $\theta_1\le\cdots\le\theta_{n_{\mathrm{vib}}}$ and orthonormal
$\mathbf c_k$. The eigenvalues equal the eigenvalues on the internal subspace (including any zeros) of
$(I-\Pi^{\mathrm{mw}}_{\mathrm{ext}})\mathsf H_{\mathrm{mw}}(I-\Pi^{\mathrm{mw}}_{\mathrm{ext}})$
and do not depend on the choice of $Z_{\mathrm{int}}$. The harmonic quantum
of mode $k$ in hartree and its wavenumber are

<a id="frq-eq-005"></a>
**Equation `FRQ-EQ-005`**

$$
\hbar\omega_k=\operatorname{sign}(\theta_k)\sqrt{\lvert\theta_k\rvert},\qquad \tilde\nu_k=\hbar\omega_k\times f_{\mathrm{cm}^{-1}},
$$

where $f_{\mathrm{cm}^{-1}}$ is the factor "hartree to cm⁻¹" of the
[constants set](../../design/units-and-constants.md#derived-conversion-factors)
and a negative value denotes an imaginary frequency. The normal modes are the
mass-weighted unit vectors $\boldsymbol\ell_k$; Cartesian displacements are
$\mathsf M^{-1/2}\boldsymbol\ell_k$ up to normalization.

The frequencies are harmonic frequencies of the surface only at a stationary
geometry ([`FRQ-EQ-104`](../../derivations/gradients/harmonic-frequencies.md#frq-eq-104));
at another geometry the same equations define the projected quantities that
are reported with a warning.
