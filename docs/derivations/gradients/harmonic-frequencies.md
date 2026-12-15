# Derivation of harmonic frequencies from finite-difference gradients

M5 part D, independent derivation for review. Use the
[notation](../../formulation/notation.md#nuclear-derivatives-optimization-and-frequencies-proposed),
the [working notes](../../notes/gradients/m5-gradients-notes.md) and the
normative [specification](../../formulation/gradients/harmonic-frequencies.md).
Nuclei are classical point masses moving on the Born–Oppenheimer surface
$E(\mathsf r)$ of a single electronic branch; the harmonic approximation
keeps the quadratic term of $E$ about a stationary geometry.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`FRQ-EQ-101`](#frq-eq-101) | Harmonic equations of motion in mass-weighted coordinates | [`FRQ-EQ-101`](#frq-eq-101) |
| [`FRQ-EQ-102`](#frq-eq-102) | Atomic unit of the mass-weighted curvature | [`FRQ-EQ-102`](#frq-eq-102) |
| [`FRQ-EQ-103`](#frq-eq-103) | Wavenumber from the angular frequency | [`FRQ-EQ-103`](#frq-eq-103) |
| [`FRQ-EQ-104`](#frq-eq-104) | Hessian identities from translation and rotation | [`FRQ-EQ-104`](#frq-eq-104) |
| [`FRQ-EQ-105`](#frq-eq-105) | Mass-weighted overlap of translations and rotations | [`FRQ-EQ-105`](#frq-eq-105) |
| [`FRQ-EQ-106`](#frq-eq-106) | Error of the central difference | [`FRQ-EQ-106`](#frq-eq-106) |
| [`FRQ-EQ-107`](#frq-eq-107) | First-order change of a squared frequency | [`FRQ-EQ-107`](#frq-eq-107) |

<a id="harmonic-motion"></a>
## Harmonic motion

Let $\mathsf r_0$ be stationary, $\mathsf d=\mathsf r-\mathsf r_0$ and
$\mathsf H$ the Cartesian Hessian at $\mathsf r_0$. Let $\mathsf M$ be the
diagonal matrix holding each nuclear mass $M_A$ three times. The classical
Lagrangian $\tfrac12\dot{\mathsf d}^{T}\mathsf M\dot{\mathsf d}-\tfrac12\mathsf d^{T}\mathsf H\mathsf d$
gives $\mathsf M\ddot{\mathsf d}=-\mathsf H\mathsf d$. In mass-weighted
coordinates $\mathsf q=\mathsf M^{1/2}\mathsf d$,

<a id="frq-eq-101"></a>
**Equation `FRQ-EQ-101`**

$$
\ddot{\mathsf q}=-\mathsf H_{\mathrm{mw}}\mathsf q,\qquad \mathsf H_{\mathrm{mw}}=\mathsf M^{-1/2}\mathsf H\mathsf M^{-1/2},\qquad \mathsf H_{\mathrm{mw}}\boldsymbol\ell_k=\theta_k\boldsymbol\ell_k .
$$

$\mathsf H_{\mathrm{mw}}$ is symmetric; its orthonormal eigenvectors
$\boldsymbol\ell_k$ decouple the motion into independent oscillators
$\mathsf q(t)=\sum_k c_k(t)\boldsymbol\ell_k$ with $\ddot c_k=-\theta_kc_k$.
For $\theta_k>0$ the angular frequency is $\omega_k=\sqrt{\theta_k}$; for
$\theta_k<0$ the motion is unbounded and the mode is reported as imaginary,
by convention with a negative signed value $-\sqrt{-\theta_k}$.

<a id="units"></a>
## Units

With masses in electron masses $m_e$, lengths in bohr $a_0$ and energies in
hartree $E_{\mathrm h}$, an entry of $\mathsf H_{\mathrm{mw}}$ has the unit
$E_{\mathrm h}a_0^{-2}m_e^{-1}$. The definition of the hartree,
$E_{\mathrm h}=\hbar^{2}/(m_ea_0^{2})$, gives

<a id="frq-eq-102"></a>
**Equation `FRQ-EQ-102`**

$$
\frac{E_{\mathrm h}}{a_0^{2}m_e}=\frac{E_{\mathrm h}^{2}}{\hbar^{2}},
$$

so $\sqrt{\theta_k}$ is in units of $E_{\mathrm h}/\hbar$ and the
vibrational quantum $\hbar\omega_k$ is $\sqrt{\theta_k}$ hartree. A
wavenumber is $\tilde\nu=\nu/c=\omega/(2\pi c)=\hbar\omega/(hc)$; with the
energy $\hbar\omega_k$ in hartree and the factor "hartree to cm⁻¹" of
[`units-and-constants.md`](../../design/units-and-constants.md#derived-conversion-factors),
computed there as $E_{\mathrm h}/(100hc)$ with SI values (the 100 converts
reciprocal meters to reciprocal centimeters):

<a id="frq-eq-103"></a>
**Equation `FRQ-EQ-103`**

$$
\tilde\nu_k\ [\mathrm{cm}^{-1}]=\big(\hbar\omega_k\ [E_{\mathrm h}]\big)\times\frac{E_{\mathrm h}}{100hc}.
$$

No factor $2\pi$ appears, because the conversion factor contains $h$ and the
energy contains $\hbar$. Masses tabulated in unified atomic mass units are
converted with the existing factor $1/(m_e/\mathrm u)$ from the same
document. Only CODATA 2022 values already in the constants set are needed.

<a id="external-motion"></a>
## Translations and rotations

Differentiate the translational identity $\sum_A\mathbf g_A(\mathsf r)=\mathbf 0$
of [`GRD-EQ-006`](../../formulation/gradients/hartree-fock-gradients.md#grd-eq-006),
valid at every geometry, with respect to $\mathsf r$: $\mathsf H\mathsf t_{\iota}=0$
exactly. For rotations, $\mathsf g(\mathsf r)^{T}\mathsf w_{\iota'}(\mathsf r)=0$
at every geometry, with the rotation vector about axis $\mathbf e_{\iota'}$,
$(\mathsf w_{\iota'})_A=\mathbf e_{\iota'}\times(\mathbf R_A-\mathbf o)$, as in
[`OPT-EQ-001`](../../formulation/gradients/geometry-optimization.md#opt-eq-001).
Its derivative contains the derivative of $\mathsf w_{\iota'}$, which is
block diagonal with blocks $[\mathbf e_{\iota'}]_{\times}$ (the cross-product
matrix of $\mathbf e_{\iota'}$) when $\mathbf o$ is held fixed (for the
centroid or the center of mass the moving origin adds a term proportional
to $\sum_A\mathbf g_A=\mathbf 0$):

<a id="frq-eq-104"></a>
**Equation `FRQ-EQ-104`**

$$
\mathsf H\mathsf t_{\iota}=\mathsf 0,\qquad (\mathsf H\mathsf w_{\iota'})_A=[\mathbf e_{\iota'}]_{\times}\mathbf g_A=\mathbf e_{\iota'}\times\mathbf g_A .
$$

At a stationary geometry both vanish, and in mass-weighted coordinates
$\mathsf H_{\mathrm{mw}}\mathsf M^{1/2}\mathsf t_{\iota}=\mathsf H_{\mathrm{mw}}\mathsf M^{1/2}\mathsf w_{\iota'}=\mathsf 0$:
three translations and up to three rotations are exact zero modes. Away from
stationarity the rotations couple to the gradient; projecting them out then
yields frequencies of a modified matrix, and the design reports a warning.

**Choice of the rotation origin.** Replacing $\mathbf o$ by $\mathbf o'$
changes $(\mathsf w_{\iota'})_A$ by the nucleus-independent vector
$\mathbf e_{\iota'}\times(\mathbf o-\mathbf o')$, a combination of the
translations $\mathsf t_{\iota}$. The span of translations and rotations,
with or without mass weighting, is therefore the same for every origin, and
so are the projector
[`FRQ-EQ-003`](../../formulation/gradients/harmonic-frequencies.md#frq-eq-003),
which orthonormalizes that span, and the projected frequencies. The origin affects translation–rotation orthogonality, not the span.
The mass-weighted cross term is

<a id="frq-eq-105"></a>
**Equation `FRQ-EQ-105`**

$$
\big(\mathsf M^{1/2}\mathsf t_{\iota}\big)^{T}\big(\mathsf M^{1/2}\mathsf w_{\iota'}\big)=\mathbf e_{\iota}\cdot\Big(\mathbf e_{\iota'}\times\sum_AM_A(\mathbf R_A-\mathbf o)\Big),
$$

which vanishes for all $\iota$ and $\iota'$ exactly when $\mathbf o$ is the
center of mass $\mathbf R_{\mathrm{cm}}=\sum_AM_A\mathbf R_A/\sum_AM_A$.
The center of mass, used in
[`FRQ-EQ-003`](../../formulation/gradients/harmonic-frequencies.md#frq-eq-003), is thus a convenient choice and not
a requirement; the centroid of the optimizer would give the same projector.
The rank of the external space is six for a nonlinear arrangement, five for
a linear one (rotation about the axis moves no nucleus) and three for one
nucleus. Because the span does not depend on the origin and every
point-group operation maps translations to translations and rotations about
a fixed point to rotations about its image, the unweighted rigid span is
invariant. Its orthogonal projector commutes with the action. This argument
extends to the weighted projector for operations preserving the assigned
masses, not in general for isotope exchanges. Rotations need not be mutually
orthogonal even about the center of mass.

<a id="finite-difference-hessian"></a>
## Finite-difference Hessian

The column of $\mathsf H$ belonging to coordinate $k$ is the derivative of
the analytic gradient along $\mathbf e_k$ (Pulay 1969, pp. 197–198, method C).
By Taylor's theorem with remainder for a gradient that is locally five times
continuously differentiable, the central difference with step $h$ satisfies

<a id="frq-eq-106"></a>
**Equation `FRQ-EQ-106`**

$$
\frac{\mathsf g(\mathsf r_0+h\mathbf e_k)-\mathsf g(\mathsf r_0-h\mathbf e_k)}{2h}=\mathsf H\mathbf e_k+\frac{h^{2}}{6}\frac{\partial^{3}\mathsf g}{\partial r_k^{3}}(\mathsf r_0)+O(h^{4}) .
$$

If each evaluated gradient carries an error of size at most $\varepsilon_g$
(finite SCF convergence, rounding), the difference adds at most
$\varepsilon_g/h$. The sum $K_3h^{2}/6+\varepsilon_g/h$, with $K_3$ a bound
on the third derivatives, is smallest at $h=(3\varepsilon_g/K_3)^{1/3}$,
where the total is of order $\varepsilon_g^{2/3}K_3^{1/3}$. Assuming a well-conditioned branch with
gradient error first order in the SCF residual, model $\varepsilon_g$ as scaling
with the orbital-gradient threshold $8e^{3/4}$ of [M3](../../design/scf.md#thresholds),
which motivates the step $h\propto e^{1/4}$ of the design and an expected
Hessian error of order $e^{1/2}$. The design constant is calibrated, not
derived from a bound on $K_3$. The difference matrix is not exactly
symmetric; its symmetric part keeps the exact Hessian and removes the
antisymmetric error, and the size of the antisymmetric part is a measured
diagnostic.

<a id="sensitivity"></a>
## Sensitivity of the frequencies

At fixed projection, for a simple positive mode, a symmetric perturbation $\delta\mathsf H_{\mathrm{mw}}$
changes it to first order by

<a id="frq-eq-107"></a>
**Equation `FRQ-EQ-107`**

$$
\delta\theta_k=\boldsymbol\ell_k^{T}\delta\mathsf H_{\mathrm{mw}}\boldsymbol\ell_k,\qquad \delta\omega_k=\frac{\delta\theta_k}{2\omega_k} .
$$

The frequency derivative is singular at zero; the formula as printed does
not apply to the signed imaginary-mode convention. For a positive mode,
a Hessian error therefore produces a frequency error inversely proportional
to the frequency: small frequencies (soft modes, nearly free internal
rotations) are the least accurate, and residual external modes of nonzero
size can mix with them. For degenerate eigenvalues only the eigenvalues, not
the individual eigenvectors, are stable.

## Symbolic verification

[`verify_frequencies.py`](../../../tools/symbolic/verify_frequencies.py) checks
[`FRQ-EQ-104`](#frq-eq-104) for a symbolic rotation-invariant model energy
quartic in three particles' coordinates, [`FRQ-EQ-105`](#frq-eq-105) for symbolic masses and
positions, and the constant, quadratic and fourth-order coefficients in
[`FRQ-EQ-106`](#frq-eq-106) for a fifth-degree Taylor polynomial. It assumes
positive masses, real coordinates and derivatives and a nonzero real step;
it does not prove electronic regularity or a remainder bound.
