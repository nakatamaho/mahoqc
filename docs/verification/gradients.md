# Verification plan for gradients, geometry optimization and frequencies

Plan for M5 (2026-12-13), **proposed**; no implementation record yet. It
keeps the three layers of the [verification policy](README.md) separate:
source fidelity, mathematical correctness, implementation correctness. The
specification is in [`derivative-integrals.md`](../formulation/gradients/derivative-integrals.md),
[`hartree-fock-gradients.md`](../formulation/gradients/hartree-fock-gradients.md),
[`geometry-optimization.md`](../formulation/gradients/geometry-optimization.md)
and [`harmonic-frequencies.md`](../formulation/gradients/harmonic-frequencies.md);
the design in [`gradients.md`](../design/gradients.md). Owner decision 3
requires derivative integrals to be checked by finite differences and an
independent Python reference. Every production result must have an oracle
that does not share its algorithm: raising and lowering are checked against
differentiation of independently computed integrals, analytic gradients
against differences of energies, the optimizer against problems with known
minima, frequencies against analytic oscillators.

<a id="source-fidelity"></a>
## Source fidelity

Scope of the sources read is in the
[working notes](../notes/gradients/m5-gradients-notes.md#sources-consulted).
A second reader is to compare, on the page images:

- MEST Eq. (9.2.5), p. 340, with [`DRV-EQ-001`](../formulation/gradients/derivative-integrals.md#drv-eq-001)
  (sign of the center derivative and of the lowering term);
- MEST Eqs. (9.9.1), (9.9.7), pp. 373–374, and Eq. (9.9.10), p. 374
  (differentiated Hermite Coulomb integrals with raised indices and sign
  $(-1)^{e+f+g}$), with the sign of
  [`DRV-EQ-006`](../formulation/gradients/derivative-integrals.md#drv-eq-006);
- MEST Eq. (9.3.4), p. 345, and Eq. (9.3.14), p. 346, with
  [`DRV-EQ-008`](../formulation/gradients/derivative-integrals.md#drv-eq-008),
  and the paragraph following Eq. (4.2.73), p. 123, with
  [`GRD-EQ-006`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-006);
- Pulay (1969) Eqs. (3), (6), (7), pp. 199–200, with
  [`GRD-EQ-002`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-002)
  and [`GRD-EQ-003`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-003)
  for RHF, including the factor two between his $D$ and our $P$;
- Fletcher (1970) Eq. (6), p. 319, with [`OPT-EQ-005`](../formulation/gradients/geometry-optimization.md#opt-eq-005),
  and the positivity remark on p. 318;
- Schlegel (1982), p. 216, for the four convergence measures of
  [`OPT-EQ-006`](../formulation/gradients/geometry-optimization.md#opt-eq-006);
- Wang et al. (2021), p. 030003-5, and Meija et al. (2016), Sec. 4, for the
  meaning of the columns named in the
  [isotope data format](../design/gradients.md#isotope-mass-data), before
  any value is imported.

The UHF and ROHF energy-weighted density and the retained-space complement
term have no source in the literature consulted; they rest on the
[derivation](../derivations/gradients/hartree-fock-gradients.md) and on the
numerical oracles below. This is recorded as such, not as source fidelity.

<a id="mathematical-correctness"></a>
## Mathematical correctness

Planned SymPy programs under `tools/symbolic/` (names provisional), each
with the header required by [`AGENTS.md`](../../AGENTS.md) (source and target
equation IDs, assumptions, derivation document), exact arithmetic and
differences simplified to zero:

| Program | Transformations checked |
| --- | --- |
| `verify_derivative_integrals.py` | [`DRV-EQ-101`](../derivations/gradients/derivative-integrals.md#drv-eq-101) for $a_x\le4$; [`DRV-EQ-105`](../derivations/gradients/derivative-integrals.md#drv-eq-105) from the integral form of $F_n$; [`DRV-EQ-107`](../derivations/gradients/derivative-integrals.md#drv-eq-107) and [`DRV-EQ-108`](../derivations/gradients/derivative-integrals.md#drv-eq-108) for one-dimensional overlap and kinetic factors with symbolic centers and exponents |
| `verify_hf_gradient.py` | [`GRD-EQ-101`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-101) → [`GRD-EQ-102`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-102); [`GRD-EQ-106`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-106) → [`GRD-EQ-107`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-107) for RHF, UHF and nested ROHF occupation patterns with symbolic Fock entries; [`GRD-EQ-108`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-108) for a rational one-parameter overlap family |
| `verify_optimization.py` | [`OPT-EQ-103`](../derivations/gradients/geometry-optimization.md#opt-eq-103) to [`OPT-EQ-106`](../derivations/gradients/geometry-optimization.md#opt-eq-106) with symbolic symmetric matrices of order three |
| `verify_frequencies.py` | [`FRQ-EQ-104`](../derivations/gradients/harmonic-frequencies.md#frq-eq-104) for a rotation-invariant three-particle model energy; [`FRQ-EQ-105`](../derivations/gradients/harmonic-frequencies.md#frq-eq-105); the leading term of [`FRQ-EQ-106`](../derivations/gradients/harmonic-frequencies.md#frq-eq-106) |

A further exact check of the whole gradient formula, independent of the
step-by-step derivation: for a model with two or three orthonormal-at-origin
AOs whose overlap, core and repulsion entries are given rational polynomials
in one nuclear parameter, solve the determinant in closed form (paired or
spin-polarized two-level models), differentiate the energy symbolically and
compare with [`GRD-EQ-005`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-005)
evaluated from the same polynomials. Include one model in which a dropped
overlap eigenvector rotates with the parameter, so that
[`GRD-EQ-004`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-004)
is nonzero.

<a id="independent-oracles"></a>
## Independent oracles

<a id="oracles-a"></a>
### A. Derivative integrals

- **Finite differences of independent integrals (primary).** Extend the
  existing independent oracle [`integral-oracles.py`](../../tools/reference/integral-oracles.py)
  (Obara–Saika and quadrature routes, not McMurchie–Davidson) with a driver
  that displaces one center by $\pm h$, $\pm2h$ in mpmath at 60 digits and
  forms the fourth-order central difference
  $[8(I_{+h}-I_{-h})-(I_{+2h}-I_{-2h})]/(12h)$ with $h$ between
  $10^{-12}$ and $10^{-10}$ bohr. At 60 digits the rounding term, about
  $10^{-60}/h$, stays below $10^{-48}$, and the truncation term
  $h^{4}f^{(5)}/30$ stays below $10^{-30}$ relative even for the tightest
  core exponents (each center derivative scales roughly with
  $\sqrt{2\xi}$). The difference between the values at $h$ and $h/2$
  (Richardson) is used only as an estimate of the oracle's own error, not
  to extrapolate. Accept an oracle value only when that estimate is below
  $10^{-25}$ relative to the integral scale, a margin of about five orders
  over the expected error at these steps. The driver does not use raising
  or lowering. Cover every center (including the operator
  center of each attraction term), angular momenta up to $\ell=3$
  (Cartesian and spherical), coincident centers, the operator center on a
  Gaussian center and on $\mathbf P$, and large and small exponents.
- **Exact raising identity.** Compare the production derivative primitive
  with the symbolic derivative of [`GBS-EQ-001`](../formulation/basis/gaussian-basis.md#gbs-eq-001)
  integrated by the oracle's quadrature for a few one-dimensional cases.
- **Sum rules.** [`DRV-EQ-008`](../formulation/gradients/derivative-integrals.md#drv-eq-008)
  for every block, as a floating-point comparison scaled by the sum of the
  absolute values of the summed entries.

<a id="oracles-b"></a>
### B. Gradients

- **Energy differences at high precision.** For every gradient case and
  method, compare the analytic gradient in MPFR-512 with the fourth-order
  central difference of production energies at $h=10^{-6}$ and
  $5\times10^{-7}$ bohr, SCF thresholds tightened to $e^{9/10}$ for energy
  change and $e^{4/5}$ for the orbital gradient. This checks the gradient
  implementation against the energy implementation, verified in M3; it
  does not share the gradient formula. The retained set must be the same at
  all displaced points (check counts and the gap).
- **Independent Python energies.** For H2 in minimal bases, differentiate
  the energy of the paired determinant computed by
  [`scf-paired-oracle.py`](../../tools/reference/scf-paired-oracle.py) with
  mpmath (`mpmath.diff` at 50 digits) along the bond; for the UHF and ROHF
  models of [`scf-uhf-oracle.py`](../../tools/reference/scf-uhf-oracle.py),
  differentiate the directly minimized energy with respect to a model
  parameter that moves a center. These do not use MahoQC code.
- **Truncated retained space.** Four collinear hydrogen atoms (neutral
  singlet) with unequal spacings of 0.5, 0.4 and 0.6 bohr, each with a
  single diffuse s function (exponent 0.05) given inline, with the overlap
  cutoff raised by input to drop exactly one mode; the unequal spacings make
  the dropped eigenvector rotate with the geometry.
  Compare the analytic gradient with and without
  [`GRD-EQ-004`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-004)
  against energy differences; the term must be necessary for agreement.
  Calibrate the constructed geometry before freezing so that the gap
  between retained and dropped eigenvalues is resolved in every type.
- **Invariants.** [`GRD-EQ-006`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-006)
  per term and in total; invariance of the gradient (rotated accordingly)
  under a rigid rotation and translation of the input geometry, with
  spherical functions and full rank; covariance
  [`GRD-EQ-007`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-007)
  for symmetric molecules; RHF = UHF for a closed-shell determinant on the
  same branch; ROHF $\Omega$ against the symmetrized MO form
  $\widehat\Omega$ of [`GRD-EQ-106`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-106)
  at convergence, the difference bounded by the residual times the scale
  of $F^{\sigma}$ ([`GRD-EQ-107`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-107));
  ROHF analytic gradients against differences of ROHF energies (above);
  zero gradient for a single atom.

<a id="oracles-c"></a>
### C. Optimization

- **Synthetic providers (typed tests of `optimization`).** Closed-form
  providers implementing the `optimization` provider interface, so that
  the optimizer is tested without any SCF. Quadratic energies with known
  minima and Hessians including a soft mode ($10^{-3}$) and a stiff mode
  ($10^{2}$); a nonquadratic separable function with a unique minimum; a
  surface whose Newton step leaves the trust region on the first step; a
  surface that produces a rejected step and a skipped update. Check the
  converged point against the known minimum, the four measures, the radius
  sequence and the update decisions against hand-derived expectations.
- **Molecules.** Optimized H2 bond length against the root of the
  derivative of the independent paired-oracle energy (mpmath root finding);
  water: final gradient checked by an independent evaluation of
  `mahoqc-scf-gradient` at the final geometry and by energy differences;
  invariance of the final internal geometry (distances and angles) under a
  rigid rotation of the starting geometry. Symmetric runs keep the working
  group, and the raw symmetry defect stays below the gate at every step.

<a id="oracles-d"></a>
### D. Frequencies

- **Analytic oscillators (typed tests of `frequencies`).** A diatomic with a provider of
  the gradient of $E=\tfrac12k(R-R_0)^{2}$ along the bond: one wavenumber
  $\sqrt{k/\mu}$ times the conversion factor, with $\mu$ the reduced mass,
  five external modes; a linear and a bent triatomic with quadratic
  valence-force energies whose normal frequencies are obtained in closed
  form with SymPy; the single atom (no vibrations, three external modes).
- **Projection.** At a stationary point the external block is zero within
  the difference error; at a nonstationary point the rotational coupling
  [`FRQ-EQ-104`](../derivations/gradients/harmonic-frequencies.md#frq-eq-104)
  appears and the warning is issued. Frequencies invariant under rigid
  rotation and translation of the geometry.
- **Isotope scaling.** With constructed input masses, H2 and its doubled-mass
  analogue have wavenumbers in the ratio $\sqrt2$ on the same Hessian;
  doubling all masses divides all wavenumbers by $\sqrt2$.
- **Hessian.** Compare the finite-difference Hessian for H2 and water/STO-3G
  in MPFR-512 with second differences of energies and with the derivative of
  analytic gradients at a smaller step (Richardson), to separate the
  truncation and noise terms of [`FRQ-EQ-106`](../derivations/gradients/harmonic-frequencies.md#frq-eq-106).

<a id="implementation-correctness"></a>
## Implementation correctness

- Kernels: block shapes, ordering, slowest-varying center and direction
  axes, Cartesian versus spherical transformation on the original index,
  canonical-quartet weights against the full loop, Boys order $L+1$, the
  M2 range checks with $L+1$.
- Gradient: each term separately against the oracles; the energy-weighted
  density against $\tfrac12PFP$ (RHF) and against the MO-basis expression;
  independence of $\Omega$ from in-class rotations; the complement term zero
  at full rank; error paths (gap below gate, rank change, symmetry defect).
- Module boundaries: `optimization` and `frequencies` each link only
  `core`, `linalg` and `system`, and neither links the other (owner
  decision D2), checked by their CMake targets and by their public headers
  including no other MahoQC module; the `start` argument and the error
  propagation of each provider interface (an error of the provider names
  the evaluation index and role, with no retry); the `frequencies`
  provider returns energy and gradient, both required, and the slope and
  curvature checks run for every displaced evaluation, the overlap check
  for every displaced evaluation that supplies `continuity` (every HF
  evaluation) (judge decision J1 of 2026-12-13); masses are resolved
  during validation, before the reference evaluation, and the isotope
  table is read only if some atom has no input mass; re-projection and gradient projection with a given
  `optimization` symmetry constraint; the Hessian defect with given
  `frequencies` symmetry operations.
- Rigid-motion vectors in `system` (owner decision D2): with unit weights
  and the centroid they reproduce
  [`OPT-EQ-001`](../formulation/gradients/geometry-optimization.md#opt-eq-001),
  with weights $\sqrt{M_A}$ and the center of mass
  [`FRQ-EQ-003`](../formulation/gradients/harmonic-frequencies.md#frq-eq-003);
  span dimension 6, 5 and 3 for a nonlinear, a linear and a one-nucleus
  geometry; the span is unchanged by a change of origin. The
  orthonormalization in `system` (judge decision J2 of 2026-12-13), the
  only one used by `optimization` and `frequencies`, modified Gram–Schmidt
  applied twice on plain arrays, with `system` linking no `linalg`
  (checked by its CMake target and headers): orthonormal vectors
  to rounding, the same span as the six raw vectors, $n_{\mathrm{ext}}$
  equal to 6, 5 and 3 in the cases above, and the documented cutoff
  applied at a constructed nearly linear geometry.
- Isotope data, when imported (owner decisions D4, D5): the file holds only
  `atomic_number`, `symbol`, `mass_number` and `atomic_mass` per element plus
  the attribution; the import tool stops with an error on a constructed tie
  of the two largest representative abundances.
- Provider: carried guess passes the M3 metric and span checks; ROHF
  nesting kept; branch diagnostic and warning on a constructed branch jump
  in the optimizer; in `mahoqc-frequencies` the same jump, and a synthetic
  provider whose energy or gradient jumps at one displaced point, give
  `numerical_failure` through the overlap, slope or curvature check, while
  smooth providers pass all checks.
- Optimizer acceptance: with synthetic energy noise above the predicted
  change, steps are accepted only when the projected gradient does not
  increase in norm or has a nonpositive component along the step; an
  uphill step inside the noise band whose projected gradient grows in norm
  and has a positive component along the step is rejected.
- Optimizer and frequencies: input validation, floors of user thresholds,
  defaults echoed, cap exhaustion, trust collapse, deterministic order of
  displaced evaluations, output shapes and side-car descriptors in every
  scalar encoding, error documents without partial results.
- Hostile-environment run for the new executables as for M3.

<a id="precision-per-type"></a>
## Precision per type

Run every case in binary32, binary64, binary128 and MPFR-256, and the
oracle comparisons in MPFR-512. Distinguish floating-point comparison
tolerances (sum rules, symmetry defects: a multiple of $e$ times the sum of
magnitudes, from the accumulated-error factor of the contraction length),
algorithmic tolerances (finite-difference step and its error estimate) and
convergence thresholds (forces, displacements). Record per type:

- the analytic-minus-difference gradient error, and its ratio to the
  orbital-gradient threshold, to calibrate the gradient-noise assumption of
  the [design](../design/gradients.md#thresholds);
- the measured Hessian asymmetry $a_{\mathsf H}$ and the wavenumber change
  between $h$ and $h/2$; in binary32 additionally the Hessian and
  wavenumber errors against binary64 for
  $h\in\{10^{-2},2\times10^{-2},3.72\times10^{-2}\}$ bohr, because a review
  measurement suggests that the default step is truncation dominated in
  binary32 (to be confirmed with binary32 derivative integrals);
- the energy noise along lines of displaced points, to calibrate the
  prefactor $c_E$ of the energy resolution and the gates of the branch
  checks of the [design](../design/gradients.md#branch-consistency);
- optimization iteration counts and the final measures.

**binary32 (owner: measured, not assumed).** Run the M5 cases in binary32
and binary64 with defaults and record $\max\lvert g_{32}-g_{64}\rvert$,
$\lvert E_{32}-E_{64}\rvert$ at the optimized geometries, the largest
coordinate difference after optimal superposition, and wavenumber
differences, on matched branches and ranks. No budget is proposed before
the measurement; the measured values and a proposed budget go to the owner.
If a binary32 case does not converge, record it and propose an expected
error for that type rather than loosening thresholds.

<a id="regression-plan"></a>
## Regression cases (`regressions/M000005/`)

Follow the [regression rules](../../regressions/README.md). Neutral systems,
spherical functions, shared geometries. New constructed geometries, each
with rounded coordinates and a construction record:

- `water-distorted`: water with O–H 0.98 and 0.94 angstrom and angle 101
  degrees, placed in the $xy$ plane. Any three nuclei are coplanar, so the
  point group is Cs (the detector reports Cs with symmetry enabled), and by
  [`GRD-EQ-007`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-007)
  the gradient lies in the molecular plane: every $z$ component vanishes
  exactly (within the symmetry gate in floating point); the six in-plane
  components are nonzero.
- `ammonia-distorted`: a perturbed ammonia with four nuclei, N–H lengths
  1.00, 1.02 and 1.04 angstrom and three unequal H–N–H angles near 106
  degrees, with the nitrogen displaced from the axis of the hydrogen
  triangle so that no operation other than the identity maps the nuclei
  onto themselves; the construction record states the parameters, and the
  case README records that the detector finds C1. All twelve gradient components are nonzero.
- `h4-diffuse`: the constructed truncation model above. Types:
binary32, binary64, binary128 and MPFR-256 unless stated.

| Case | Executable | Method / basis | Purpose |
| --- | --- | --- | --- |
| `grad-rhf-h2-sto3g` | `mahoqc-scf-gradient` | RHF / STO-3G | Smallest gradient, oracle-backed |
| `grad-rhf-water-sto3g` | `mahoqc-scf-gradient` | RHF / STO-3G | C2v, symmetry enabled |
| `grad-rhf-water-off` | `mahoqc-scf-gradient` | RHF / STO-3G | Symmetry disabled, same numbers within tolerance |
| `grad-rhf-water-distorted-631g` | `mahoqc-scf-gradient` | RHF / 6-31G | Cs, out-of-plane components zero, in-plane components nonzero |
| `grad-rhf-ammonia-distorted-631g` | `mahoqc-scf-gradient` | RHF / 6-31G | C1, all twelve components nonzero |
| `grad-rhf-water-ccpvdz` | `mahoqc-scf-gradient` | RHF / cc-pVDZ | d functions; speed label after measurement |
| `grad-uhf-oh-sto3g` | `mahoqc-scf-gradient` | UHF / STO-3G | Open shell |
| `grad-rohf-oh-sto3g` | `mahoqc-scf-gradient` | ROHF / STO-3G | Two-Fock $\Omega$ |
| `grad-uhf-li-atom` | `mahoqc-scf-gradient` | UHF / STO-3G | Single atom, zero gradient |
| `grad-rhf-h4-diffuse` | `mahoqc-scf-gradient` | RHF / inline diffuse s, raised cutoff | Complement term |
| `opt-rhf-h2-sto3g` | `mahoqc-optimize` | RHF / STO-3G | Oracle bond length |
| `opt-rhf-water-sto3g` | `mahoqc-optimize` | RHF / STO-3G | Symmetric optimization |
| `opt-rhf-water-distorted-sto3g` | `mahoqc-optimize` | RHF / STO-3G, symmetry off | Unconstrained path to the same minimum |
| `opt-uhf-oh-sto3g`, `opt-rohf-oh-sto3g` | `mahoqc-optimize` | UHF, ROHF / STO-3G | Open-shell optimization |
| `freq-rhf-h2-sto3g` | `mahoqc-frequencies` | RHF / STO-3G | One mode, five external |
| `freq-rhf-water-sto3g` | `mahoqc-frequencies` | RHF / STO-3G | Three modes; not MPFR (cost) |
| `freq-uhf-oh-sto3g` | `mahoqc-frequencies` | UHF / STO-3G | Open shell; not MPFR |
| `opt-rhf-water-iteration-cap` | `mahoqc-optimize` | RHF / STO-3G, cap 2 | Expected `not_converged` |
| `freq-missing-mass` | `mahoqc-frequencies` | RHF / inline even-tempered s basis with enough functions for the 44 electrons | Constructed TcH; expected `invalid_input` at `frequencies.masses` naming the Tc atom, raised during validation before any SCF evaluation. Before the import no isotope table is installed and the error is the same `invalid_input`, not `io_failure`. Tc has no stable isotope and hence no representative isotopic abundance, so it never has a table entry and the expectation stays valid after the data import |
| `opt-bad-force-threshold` | `mahoqc-optimize` | RHF / STO-3G | Expected `invalid_input` for a force threshold below the orbital-gradient threshold |

The frequency cases use constructed input masses of exactly 1 u for H and
16 u for O, given as per-atom input overrides and labelled in the case
README as constructed and not isotope masses, because no isotope value is
committed yet (owner decision D7 of 2026-12-13); cases with physical masses
are added after the data import. The frequency and optimization cases
start at the geometries of the `opt` results only through the shared
molecule files, not through generated outputs.

Compare with calibrated per-type margins: total energy; `gradient` and each
gradient term; `final_geometry` (after checking that the atom order and
frame are unchanged; no superposition in the harness); `wavenumbers` and
`harmonic_energies`; integer fields exactly (`external_modes.count`,
`imaginary_count`, `dropped_overlap_modes`, electron counts). Do not freeze
iteration histories, trajectories, normal-mode vectors or the Hessian
asymmetry. Self references record commit, scalar type and constants set and
are change detectors only. Assign speed labels after measurement under the
[harness rule](../design/regression-harness.md#measuring-the-speed).

<a id="samples"></a>
## Samples (`samples/M000005/`)

Proposed: `grad-rhf-water-sto3g` (gradient with term breakdown),
`opt-rhf-water-sto3g` (symmetric optimization), `opt-uhf-oh-off`
(optimization with symmetry disabled), each with a self-contained input and
a README, no reference values, following the [sample rules](../../samples/README.md).
A frequencies sample is added after the isotope data are imported, so that
no sample needs constructed masses.

<a id="black-box-comparison-plan"></a>
## Black-box comparison plan

Owner: PySCF through its documented user interface only, as a separate
numerical validator, never a dependency or implementation authority. Follow
the [M3 protocol](scf.md#black-box-comparison-proposed-protocol) and the
[M4 additions](symmetry.md#d-black-box-comparison): same bohr geometry,
explicit ordered basis, spherical functions, matched AO map validated by
overlap and kinetic matrices, matched occupied projectors, one thread, no
density fitting, convergence tightened until the compared quantities are
insensitive. Before use, confirm each public call in the installed release's
user and API documentation without following source links.

| Feature | Documented interface to confirm | Compared quantity |
| --- | --- | --- |
| RHF, UHF, ROHF gradients | The nuclear-gradient method of a converged SCF object (gradient module of the user guide) | Gradient at the same geometry, after mapping atom order |
| Stationarity of MahoQC optima | Same gradient interface | PySCF gradient evaluated at the MahoQC optimized geometry; must be below the MahoQC force thresholds plus the gradient tolerance |
| Optimized energies | Geometry optimization interface, only if documented with an external optimizer installed separately | Final energy only; geometries compared through internal coordinates; trajectories never |
| Hessian | Analytic Hessian module for RHF and UHF, if documented | Cartesian Hessian entries at the same geometry |
| Frequencies | Hessian array only | Wavenumbers obtained by applying the MahoQC mass weighting and projection to the PySCF Hessian, so that masses are identical by construction |

Binary64 limits (owner decision D8 of 2026-12-13; empirical limits, not a
priori bounds): $10^{-8}$ hartree per bohr in gradient components;
$10^{-7}$ hartree per bohr squared in Hessian entries; $10^{-2}$ cm⁻¹ in
wavenumbers above 100 cm⁻¹. The PySCF analytic Hessian and the MahoQC
finite-difference Hessian differ by the MahoQC difference error (measured
in review at about $5\times10^{-8}$ hartree per bohr squared for water at
$h=2.44\times10^{-4}$ bohr), so the Hessian limit is a calibration of the
MahoQC side. The two limits are consistent by
[`FRQ-EQ-107`](../derivations/gradients/harmonic-frequencies.md#frq-eq-107):
a Hessian error of $10^{-7}$ in an H–H block changes a 100 cm⁻¹ wavenumber
by about $10^{-2}$ cm⁻¹, while the earlier proposal of $10^{-6}$ would
have allowed about $0.13$ cm⁻¹.
ROHF Hessians are compared only through differences of documented PySCF
gradients if no analytic ROHF Hessian is documented. Record release,
inputs, settings, raw differences and tightening; investigate a discrepancy
by the [mandatory route](../../SOURCE_INDEPENDENCE.md#black-box-numerical-validation),
never by editing an external value or by consulting source code.

<a id="proposed-decisions"></a>
## Proposed decisions

For owner review: the oracle set and precisions above; the constructed
geometries `water-distorted` (Cs), `ammonia-distorted` (C1) and
`h4-diffuse`; the case and sample lists and type coverage;
the binary32 measurement protocol without a prior budget; the black-box
features. Decided by the owner on 2026-12-13 and no longer proposed:
truncated retained spaces in scope (D3, case `grad-rhf-h4-diffuse`),
constructed integer masses in regression cases (D7), the black-box limits
(D8).
