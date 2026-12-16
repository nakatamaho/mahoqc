# Verification of gradients, geometry optimization and frequencies

M5, accepted by the owner on 2026-12-17. The original plan (2026-12-13) and the
implementation records distinguish planned coverage from measurements.
See also [part D](#part-d-implementation-record) and [part E](#part-e).
The [AI second reading](#source-fidelity) is complete. The
[implementation record of part A](#part-a-implementation-record) (derivative
integrals and the nuclear repulsion gradient) and the
[implementation record of part B](#part-b-implementation-record) (RHF, UHF
and ROHF gradients and `mahoqc-scf-gradient`) and the
[implementation record of part C](#part-c-implementation-record) (geometry
optimization and `mahoqc-optimize`) follow the plan. It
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

On 2026-12-16 an independent AI second reader (Pi openai/gpt-6.3-astra),
not a human, compared rendered page images with the M5 documents at
`6cea5ab`. The reader enlarged Pulay (7) and Fletcher (6). All passages
were legible, and the printed numbers and pages of the listed equations
matched. **Pass for the mathematical and column-meaning comparisons below.**
See the [working notes](../notes/gradients/m5-gradients-notes.md#sources-consulted)
for the original consultation.

| Printed source | MahoQC comparison | Verdict and scope |
| --- | --- | --- |
| MEST p. 340, (9.2.5) | [`DRV-EQ-001`](../formulation/gradients/derivative-integrals.md#drv-eq-001) | Agrees. Only the chosen axis changes. Raising has a positive coefficient twice the exponent; lowering subtracts the original power times the lowered primitive and vanishes at zero power. The original normalization stays outside the rule. |
| MEST p. 373, (9.9.1) | [`DRV-EQ-006`](../formulation/gradients/derivative-integrals.md#drv-eq-006) | Agrees. The operator-center derivatives act on the positive inverse distance, with the Gaussian pair fixed and no charge factor yet. |
| MEST p. 374, (9.9.7) | [`DRV-EQ-105`](../derivations/gradients/derivative-integrals.md#drv-eq-105) | Agrees. Changing to product-center derivatives adds the orders axis by axis and contributes one minus sign per operator-center derivative, giving $(-1)^{e+f+g}$. |
| MEST p. 374, (9.9.10) | [`DRV-EQ-006`](../formulation/gradients/derivative-integrals.md#drv-eq-006) | Agrees. At first order only the matching Hermite index rises. The kernel sign cancels the sign of the attraction, leaving $+2\pi Z_C/\zeta$. |
| MEST p. 345, (9.3.4) | [`DRV-EQ-008`](../formulation/gradients/derivative-integrals.md#drv-eq-008) | Direct agreement for overlap: the two center derivatives cancel before grouping by nucleus. |
| MEST p. 346, (9.3.14) | [`DRV-EQ-107`](../derivations/gradients/derivative-integrals.md#drv-eq-107) | Analogy only. The third derivative translates a multipole origin, not an attraction center. M5 derives the rules for attraction, kinetic energy and repulsion by translating all centers. |
| MEST p. 123, paragraph after (4.2.73) | [`GRD-EQ-006`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-006) | Agrees for total force and torque in invariant spaces, not a proof of termwise cancellation. Negating forces preserves both zero sums. M5 guarantees zero torque at full rank and for retained complete solid-harmonic representations, not generally after Cartesian truncation. |
| Pulay (1969) p. 199, (3) and density definition | [`GRD-EQ-002`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-002) | Agrees for RHF. Each spin density is $D=P/2$. In terms of $D$, the one-electron weight is $2D$ and the direct and exchange products carry factors $+2$ and $-1$. |
| Pulay p. 200, (4)–(6) | [`GRD-EQ-003`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-003) | Agrees. A particular density derivative satisfying differentiated idempotency gives the negative overlap contraction with $PFP/2$ at RHF stationarity. It does not determine a unique orbital response. |
| Pulay p. 199, (2), and p. 200, (7) | [`GRD-EQ-002`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-002), [`GRD-EQ-003`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-003) | Equations agree; prose corrected. Equation (7) expands the negative of the wave-function force. Both one-electron and all four two-electron basis slots contribute, along with overlap. The explicit operator derivative is separate. |
| Fletcher (1970) pp. 318–319, (6) | [`OPT-EQ-005`](../formulation/gradients/geometry-optimization.md#opt-eq-005) | Agrees for the direct Hessian approximation, not its inverse. With $\Gamma,\delta,\gamma$ mapped to $\mathsf B,\mathsf s,\mathsf y$, both rank-one corrections have the stated signs and denominators. |
| Fletcher p. 318 and p. 319 below (6) | [`OPT-EQ-105`](../derivations/gradients/geometry-optimization.md#opt-eq-105) | Agrees. Positive curvature preserves positive definiteness. Projection, the numerical margin and skipping an update are M5 choices. |
| Schlegel (1982) p. 216 | [`OPT-EQ-006`](../formulation/gradients/geometry-optimization.md#opt-eq-006) | Agrees on all four measures: RMS and maximum absolute component for both gradient and estimated displacement. Schlegel describes values below thresholds. M5 accepts equality and specifies the thresholds, projected Cartesian gradient, predicted next step and RMS divisor. |
| Wang et al. (2021) p. 030003-5, Table I key | [Mass fields](../design/gradients.md#isotope-mass-data) | Agrees on atomic number, symbol, mass number and atomic mass in micro-u, distinct from mass excess in keV. The one-standard-deviation statement concerns mass excess, not explicitly atomic mass. M5 rejects `#` entries because they are not wholly experimental. |
| Meija et al. (2016) Sec. 4, pp. 295 and 302, Table 1 | [Abundance fields](../design/gradients.md#isotope-mass-data) | Agrees. Columns 1–3 identify the nuclide. Column 9 gives representative abundances, sometimes intervals, unlike Column 6 for a single source. Selecting the largest, refusing unresolved ties and disallowing fallback are M5 rules. |

**Disposition.** The prose after [`GRD-EQ-101`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-101)
and the notes now distinguish force from gradient for stationary RHF without
truncation. The notes distinguish the start of Meija's Sec. 4 (p. 295)
from the Column 9 explanation (p. 302). The optimization and isotope
records now distinguish M5 conventions from the statements by Schlegel and
Wang. No equation, sign, threshold, data format or isotope value changed.

**Limits.** This was not a human review or an implementation check. The
reader did not check individual isotope values or Table A. The owner
approved the two-transcription import on 2026-12-15 without requiring human
page review; the [part D checks](#part-d-implementation-record) are separate.

The UHF and ROHF energy-weighted density and the retained-space complement
term have no source in the literature consulted; they rest on the
[derivation](../derivations/gradients/hartree-fock-gradients.md) and on the
numerical oracles below. This is recorded as such, not as source fidelity.

<a id="mathematical-correctness"></a>
## Mathematical correctness

SymPy programs under `tools/symbolic/` (implemented where marked; the others
planned, names provisional), each
with the header required by [`AGENTS.md`](../../AGENTS.md) (source and target
equation IDs, assumptions, derivation document), exact arithmetic and
differences simplified to zero:

| Program | Transformations checked |
| --- | --- |
| [`verify_derivative_integrals.py`](../../tools/symbolic/verify_derivative_integrals.py) (implemented, part A; see the [implementation record](#part-a-implementation-record)) | [`DRV-EQ-101`](../derivations/gradients/derivative-integrals.md#drv-eq-101) for $a_x\le4$; [`DRV-EQ-105`](../derivations/gradients/derivative-integrals.md#drv-eq-105) from the integral form of $F_n$; [`DRV-EQ-107`](../derivations/gradients/derivative-integrals.md#drv-eq-107) and [`DRV-EQ-108`](../derivations/gradients/derivative-integrals.md#drv-eq-108) for one-dimensional overlap and kinetic factors with symbolic centers and exponents |
| [`verify_hf_gradient.py`](../../tools/symbolic/verify_hf_gradient.py) (implemented, part B; see the [implementation record](#part-b-implementation-record)) | [`GRD-EQ-101`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-101) → [`GRD-EQ-102`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-102); [`GRD-EQ-106`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-106) → [`GRD-EQ-107`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-107) for RHF, UHF and nested ROHF occupation patterns with symbolic Fock entries; [`GRD-EQ-108`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-108) for a rational one-parameter overlap family; the whole gradient on closed-form models (`GRD-TR-004`, below) |
| [`verify_optimization.py`](../../tools/symbolic/verify_optimization.py) (implemented, part C; see the [implementation record](#part-c-implementation-record)) | [`OPT-EQ-102`](../derivations/gradients/geometry-optimization.md#opt-eq-102) to [`OPT-EQ-106`](../derivations/gradients/geometry-optimization.md#opt-eq-106) with symbolic symmetric matrices of order three (`OPT-TR-001` to `OPT-TR-005`) |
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
is nonzero. Implemented in the fix round of part B as `GRD-TR-004` of
[`verify_hf_gradient.py`](../../tools/symbolic/verify_hf_gradient.py)
([derivation](../derivations/gradients/hartree-fock-gradients.md#symbolic-verification)):
three AOs with a parity, the overlap not orthonormal at the origin but with
one dropped even eigenvector rotating with the parameter; a paired and a
spin-polarized determinant, both known in closed form by parity; the chain
[`GRD-EQ-108`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-108)
→ [`GRD-EQ-109`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-109)
→ [`GRD-EQ-004`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-004)
and the whole of [`GRD-EQ-005`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-005)
checked exactly in the field of rational functions of the parameter.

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
  central difference of production energies at $h=10^{-12}$ and
  $5\times10^{-13}$ bohr, SCF thresholds tightened to $e^{9/10}$ for energy
  change and $e^{4/5}$ for the orbital gradient. (Amended in the fix round of
  part B, from $h=10^{-6}$: the truncation error of the difference is then
  about $10^{-48}$ hartree/bohr and its rounding error about $10^{-138}$, so
  that it resolves the binary128 gradient errors; the Richardson value
  $(16D(h/2)-D(h))/15$, with the estimate from one more pair of energies at
  $\pm h/4$, resolves the mpfr-256 errors. Acceptance uses the estimates
  with a floor far below them, $10^{-100}$ hartree/bohr.) This checks the gradient
  implementation against the energy implementation, verified in M3; it
  does not share the gradient formula. The retained set must be the same at
  all displaced points (check counts and the gap).
- **Independent Python energies.** For H2 in minimal bases, differentiate
  the energy of the paired determinant computed by
  [`scf-paired-oracle.py`](../../tools/reference/scf-paired-oracle.py) with
  mpmath (`mpmath.diff` at 50 digits) along the bond; for the UHF and ROHF
  models of [`scf-uhf-oracle.py`](../../tools/reference/scf-uhf-oracle.py),
  differentiate the directly minimized energy with respect to a model
  parameter that moves a center. These do not use MahoQC code. The UHF/ROHF
  model oracle was assigned to part E (judge decision on the part B review):
  in part B the open-shell gradients are covered by oracle B1 (open-shell
  cases including a truncated ROHF case), the typed energy differences, and
  the exact spin-polarized model of `GRD-TR-004`; part E adds the
  independent open-shell comparison together with the black-box comparison.
  Specifically, move H along the OH axis about 1.85 bohr. Use the M3
  directly minimized energies at both signs of 0.00001 and 0.000005 bohr,
  recomputing the nuclear term too. Require the two central slopes to agree
  within 1e-9 hartree/bohr (second-order step error at a derivative scale
  of ten atomic units) and the finer one to match the binary64 H component
  within the same allowance. This is independent of the SCF and gradient
  solvers, **not** of the M2 integrals.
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
- Isotope data (owner decisions D4, D5): the file holds only
  `atomic_number`, `symbol`, `mass_number` and `atomic_mass` per element plus
  the attribution; the transcriptions must have no unresolved choices. There is no
  repository importer of abundance data to test for ties.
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
- the printed-energy noise proxy along lines of displaced points, to calibrate the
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

The table below is the **original candidate list**, not a claim that every
row was installed. The [M5 manifest](../../regressions/M000005/README.md)
is the actual suite; [part E](#part-e) records its scope. The candidates
follow the [regression rules](../../regressions/README.md). Neutral systems,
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
| [`freq-rhf-water-sto3g`](../../regressions/M000005/freq-rhf-water-sto3g/input.json) | `mahoqc-frequencies` | RHF / STO-3G | Three modes; binary64 |
| [`freq-uhf-oh-sto3g`](../../regressions/M000005/freq-uhf-oh-sto3g/input.json) | `mahoqc-frequencies` | UHF / STO-3G | Open shell; binary64 |
| `opt-rhf-water-iteration-cap` | `mahoqc-optimize` | RHF / STO-3G, cap 2 | Expected `not_converged` |
| `freq-missing-mass` | `mahoqc-frequencies` | RHF / inline even-tempered s basis with enough functions for the 44 electrons | Constructed TcH; expected `invalid_input` at `frequencies.masses` naming the Tc atom, raised during validation before any SCF evaluation. Tc has no stable isotope and hence no representative isotopic abundance, so it never has a table entry and the expectation stays valid after the data import |
| `opt-bad-force-threshold` | `mahoqc-optimize` | RHF / STO-3G | Expected `invalid_input` for a force threshold below the orbital-gradient threshold |

Use the imported masses for the frequency regression inputs, and constructed
input overrides for scaling tests (D7). Require a common Cartesian Hessian
when only the masses change; compare its external residuals at optimized
water to the force and difference scales. Check the tetrahedral multiplicities
on a symmetric model. Inject independent slope, curvature and overlap faults
and require the named failure rather than just any error. Compare both
transcriptions byte for byte and validate the installed digest and page map. The frequency and optimization cases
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

Part D supplies the [water](../../samples/M000005/freq-rhf-water-sto3g/README.md)
and [OH](../../samples/M000005/freq-uhf-oh-sto3g/README.md) frequency samples.
Part E adds the [gradient breakdown](../../samples/M000005/grad-rhf-water-sto3g/README.md),
[symmetric water optimization](../../samples/M000005/opt-rhf-water-sto3g/README.md)
and [unconstrained OH optimization](../../samples/M000005/opt-uhf-oh-off/README.md).
Each is self-contained with no reference values, following the
[sample rules](../../samples/README.md).

<a id="black-box-comparison-plan"></a>
## Black-box comparison: PySCF 2.15.1 (2026-12-16)

Owner: PySCF through its documented user interface only, as a separate
numerical validator, never a dependency or implementation authority. Follow
the [M3 protocol](scf.md#black-box-comparison-proposed-protocol) and the
[M4 additions](symmetry.md#d-black-box-comparison): same bohr geometry,
explicit ordered basis, spherical functions, matched AO map validated by
overlap and kinetic matrices, matched occupied projectors, one thread, no
density fitting, convergence tightened until the compared quantities are
insensitive. Checked the 2.15 [molecule](https://pyscf.org/user/gto.html),
[SCF](https://pyscf.org/user/scf.html) and [optimization](https://pyscf.org/user/geomopt.html)
user guides and public API for [GTO](https://pyscf.org/pyscf_api_docs/pyscf.gto.html),
[SCF](https://pyscf.org/pyscf_api_docs/pyscf.scf.html),
[gradients](https://pyscf.org/pyscf_api_docs/pyscf.grad.html) and
[Hessians](https://pyscf.org/pyscf_api_docs/pyscf.hessian.html), without
following source links. The M2 helpers use `gto.M`, `basis.parse`, atom
symbols, coordinates, AO counts and `intor`. The validator uses the SCF
constructors, `kernel`, convergence status, `make_rdm1`, and the derivative
classes below. It is not linked into MahoQC or run by CTest.

| Feature | Public interface | Compared quantity |
| --- | --- | --- |
| RHF, UHF, ROHF gradients | `grad.rhf`, `grad.uhf`, `grad.rohf`: `Gradients(mf).kernel()` | Gradient at the same geometry, after mapping atom order |
| Stationarity of MahoQC optima | Same gradient interface | PySCF gradient evaluated at the MahoQC optimized geometry; must be below the MahoQC force thresholds plus the gradient tolerance |
| Optimized energies | Neither geomeTRIC nor PyBerny installed | **Not compared**; a single point at our optimum is not an independent optimization |
| Hessian | `hessian.rhf`, `hessian.uhf`: `Hessian(mf).kernel()`; ROHF gradient differences | Cartesian Hessian entries at the same geometry |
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
No analytic ROHF Hessian was documented. Use the central differences and
symmetrization of [`FRQ-EQ-001`](../formulation/gradients/harmonic-frequencies.md#frq-eq-001)
with the same step, carrying the central external density to both signs.

Reproduce with `<pyscf-venv>/bin/python -I tools/blackbox/compare-gradients.py build/pi-full-release/bin`
([offline tool](../../tools/blackbox/compare-gradients.py); NumPy 2.5.5,
GCC Release, `de5cb5b`, CODATA2022). Use the [M5 inputs](../../regressions/M000005/README.md)
without modifying the defaults. For ROHF optimization change only `method.name`
in the UHF optimization; run ROHF frequencies at that final geometry with
symmetry still off. Water is neutral RHF (5/5), OH neutral doublet (5/4).
Use each actual bohr result in atom order, including symmetry projection;
the tool prints those coordinates and the full signed differences. For a
frequency run recover the occupied spaces by a fresh symmetry-off gradient
at the reference point and check its gradient against the reported one.

Expand spherical STO-3G in MahoQC shell order from the pinned BSE file
(SHA-256 `6e9edeb7ae5ee1c4155dbc84b8bad9b74f07077f8136c7531f86d7f0d358b638`).
M2 calibration gave s identity and p permutation 0,2,1, all positive.
Across the nine points the largest overlap difference was 5.55e-16
(dimensionless) and the largest kinetic difference 1.07e-14 hartree.
All spaces had full rank. Require the M3 relative-scale 1e-10 AO gates and 1e-7 spin projector
Frobenius gate, with [OH azimuth alignment](../design/regression-harness.md#oh-azimuth-alignment)
for both spins. Check the twelve ROHF displacements too, rotating the O p
shell into a bond-aligned frame before aligning the azimuth.

External settings: symmetry off, ordinary non-direct HF, no density fitting,
200 cycles, `1e` guess then preceding density. Tighten `(conv_tol,
conv_tol_grad, conv_tol_cpscf)` from `(1e-13,1e-9,1e-10)` to
`(1e-14,1e-11,1e-12)`; for ROHF differences additionally tighten the middle
entry to 1e-12 then 1e-13. Require final changes below a tenth of D8 to
separate convergence sensitivity from disagreement. For wavenumbers use
the reported electron masses, the orthogonal complement of the mass-weighted
translations and rotations by SVD, and the CODATA2022 conversion
([`FRQ-EQ-002`](../formulation/gradients/harmonic-frequencies.md#frq-eq-002)–[`FRQ-EQ-005`](../formulation/gradients/harmonic-frequencies.md#frq-eq-005)).
All five modes exceed 100 cm⁻¹.

Signed largest component differences (MahoQC minus external), last
absolute tightening change and final maximum spin projector distance.
Gradient units are hartree/bohr. Stationarity uses the full external
maximum and RMS, against 2.38419e-7 and 1.19209e-7 plus 1e-8 respectively.

| Point | Projector | Gradient difference | Tightening | External max / RMS at optimum |
| --- | ---: | ---: | ---: | ---: |
| RHF water start | 8.39e-13 | −2.249e-13 | 4.641e-13 | — |
| RHF optimum | 7.26e-14 | −4.427e-14 | 7.305e-14 | 9.94949e-9 / 4.69459e-9 |
| RHF frequency | 1.73e-12 | +3.871e-13 | 9.193e-14 | — |
| UHF OH start | 1.38e-11 | −2.480e-13 | 2.071e-11 | — |
| UHF optimum | 2.33e-11 | −1.500e-12 | 3.625e-11 | 1.28740e-7 / 7.43283e-8 |
| UHF frequency | 5.57e-11 | +3.474e-12 | 3.632e-11 | — |
| ROHF OH start | 5.70e-13 | −1.442e-13 | 6.095e-12 | — |
| ROHF optimum | 9.46e-14 | −9.603e-15 | 7.480e-12 | 9.47857e-8 / 5.47245e-8 |
| ROHF frequency | 1.48e-12 | −3.390e-13 | 3.109e-15 | — |

| Frequency point | Hessian difference (hartree/bohr²) | Tightening | Wavenumber difference (cm⁻¹) | Tightening |
| --- | ---: | ---: | ---: | ---: |
| RHF | −2.45092e-8 | 7.694e-12 | −1.62562e-4 | 7.381e-9 |
| UHF | +3.63526e-8 | 1.338e-10 | +1.24625e-4 | 4.586e-7 |
| ROHF | +1.07119e-10 | 8.345e-10 | +4.01851e-8 | 1.679e-7 |

**Preliminary miss and reduction.** The loose ROHF Hessian missed D8;
repeating reproduced the same values. The largest error was the H x,y
entry. With H displaced along x, the two external H y derivatives were
+3.35040e-10 and −3.35040e-10; reversing x and y gave +2.51077e-10 and
−2.51077e-10. By axial bond geometry the transverse cross derivative
vanishes. Rechecking the [force-difference basis](../references/bibliography.md#pulay-1969)
and [`FRQ-EQ-106`](../derivations/gradients/harmonic-frequencies.md#frq-eq-106),
subtracting these pairs, dividing by twice 0.000244140625 bohr and averaging
predicts +1.20037e-6, versus −7.35e-12 native. Thus a gradient within D8
can still be too noisy after division by the step. The maximum absolute
Hessian errors were 1.20037e-6, 9.79932e-9, 9.20552e-10 and 1.07119e-10;
the corresponding wavenumber errors were 8.45648e-6, 1.28882e-6,
2.08072e-7 and 4.01851e-8. Displaced projector distances were at most
2.98e-9 throughout. All final limits held without changing a reference,
production code or a gate. This checks external convergence, not the
shared ROHF difference truncation error.

<a id="proposed-decisions"></a>
## Original review questions

For owner review: the oracle set and precisions above; the constructed
geometries `water-distorted` (Cs), `ammonia-distorted` (C1) and
`h4-diffuse`; the case and sample lists and type coverage;
the binary32 measurement protocol without a prior budget; the black-box
features. Decided by the owner on 2026-12-13 and no longer proposed:
truncated retained spaces in scope (D3, case `grad-rhf-h4-diffuse`),
constructed integer masses in regression cases (D7), the black-box limits
(D8).

<a id="part-a-implementation-record"></a>
## Implementation record, part A

2026-12-13 JST, M5 part A: the derivative kernels of
[`integrals`](../../modules/integrals/include/mahoqc/integrals/integrals.hpp)
(owner decision D1; definitions in
[`derivatives.hpp`](../../modules/integrals/src/derivatives.hpp)) and the
nuclear repulsion gradient [`GRD-EQ-001`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-001)
in [`molecule.hpp`](../../modules/system/include/mahoqc/system/molecule.hpp)
(plain arrays, `system` still links only `core` and `io`, judge decision J2).
All four scalar types, templated. The design points left open are resolved
under [Clarified in implementation, M5 part A](../design/gradients.md#part-a-clarifications);
no formula of the formulation was changed. AI-assisted from the MahoQC M1–M5
documents; no other quantum chemistry program, its source or its
documentation was consulted; no quantum chemistry library is used.

**Mathematical correctness.** [`verify_derivative_integrals.py`](../../tools/symbolic/verify_derivative_integrals.py)
(CTest `symbolic-derivative-integrals`) checks `DRV-TR-001` to `DRV-TR-003` of the
[derivation](../derivations/gradients/derivative-integrals.md#symbolic-verification)
exactly: [`DRV-EQ-101`](../derivations/gradients/derivative-integrals.md#drv-eq-101)
and [`DRV-EQ-102`](../derivations/gradients/derivative-integrals.md#drv-eq-102)
for $a_x\le4$; [`DRV-EQ-105`](../derivations/gradients/derivative-integrals.md#drv-eq-105)
on the integrand of $F_0$ for $t+u+v\le3$ and the sign of
[`DRV-EQ-106`](../derivations/gradients/derivative-integrals.md#drv-eq-106);
[`DRV-EQ-107`](../derivations/gradients/derivative-integrals.md#drv-eq-107)
for the one-dimensional overlap and kinetic integrands ($a,b\le3$) and
[`DRV-EQ-108`](../derivations/gradients/derivative-integrals.md#drv-eq-108)
by exact integration. 142 checks, 13 s.

**Independent oracle A.** [`derivative-integrals-test-values.py`](../../tools/reference/derivative-integrals-test-values.py)
writes [`derivative-integrals-references.txt`](../../modules/integrals/tests/data/derivative-integrals-references.txt)
(1.12 MB, 106 blocks): fourth-order central differences of oracle 3 (Obara–Saika,
double evaluation) with one center displaced, $h=2^{-34}$ bohr at 60 digits
(table `ieee`) and $h=2^{-100}$ bohr at 200 digits (table `mpfr`, 5 blocks),
with the estimate $\lvert D(h)-D(h/2)\rvert$ of every value (largest
estimate $2.0\times10^{-40}$ of the absolute companion in `ieee`, at the
operator-center term of the tight–diffuse pair, and $3.3\times10^{-121}$ in
`mpfr`; read from the data file, review A-03). The driver does not raise or
lower powers and shares no code with the C++ module. Cases: one-electron
pairs $(s,s)$, $(p,s)$, $(s,p)$, $(p,p)$, $(d,p)$, $(d,d)$ on one center, one
$p$ shell twice, $(p,d)$ with a nucleus on each Gaussian center and one on
the product center, $(s,p)$ single primitives on one center, a tight
($\xi=1024$) and a diffuse ($\xi=0.05$) shell 6 bohr apart, $(f,d)$,
$(f,f)$, $(g,d)$; repulsion quartets $(ss|ss)$ on four centers, $(ps|sp)$,
$(pp|ps)$ with one shell twice, $(ds|ps)$ with a center in the bra and the
ket, $(dp|pd)$, $(fs|ps)$, tight and diffuse; and the 81 ordered quartets of
a basis of an $s$ and a $p$ shell on one nucleus and an $s$ shell on another
(every element); Cartesian and solid-harmonic; every slot, every
direction, and the operator-center term of every nucleus; large blocks
sampled with a fixed seed. Exact raising identity: 252 overlap and kinetic
derivatives of two single-primitive blocks computed by exact SymPy
integration of the symbolic center derivative agree with the differences to
$10^{-25}$ relative (checked by the generator). Generation 1007 s with three
processes; 1427 s after the $p$ shell was added to the canonical-quartet
basis (review A-06), when every line outside that basis was reproduced byte
for byte. The nuclear repulsion gradient is checked against the numerical
derivative of the nuclear repulsion energy with mpmath at 2000 bits
([`nuclear-gradient-test-values.py`](../../tools/reference/nuclear-gradient-test-values.py),
agreeing with GRD-EQ-001 in mpmath to $10^{-400}$).

**Tests.**

| CTest | Program | Checks |
| --- | --- | --- |
| `integrals-derivatives` | [`test_derivatives.cpp`](../../modules/integrals/tests/test_derivatives.cpp) | All 10881 `ieee` values (binary32, binary64, binary128) and 486 `mpfr` values against oracle A within the M2 tolerance plus the oracle estimate; 2658 (`ieee`) and 114 (`mpfr`) translational sum rules [`DRV-EQ-008`](../formulation/gradients/derivative-integrals.md#drv-eq-008) over the reference lines, the attraction including the operator terms of all nuclei; kernel-only sum rules over every element of every evaluated block (9153 per `ieee` type, 924 `mpfr`); canonical-quartet weighting with a $p$ shell against the full loop and the references; shapes, determinism, error paths; the binary32 range refusals with $L+1$ (a needed coefficient below the range, exponent 100, and only a formed, unneeded one, exponent 60) |
| `integrals-derivatives-hostile-environment` | same | Every 10th block, under the hostile environment of M2 |
| `system-nuclear_gradient-mpfr-256`, `-512`, `-1024` (or `system-nuclear_gradient`), each with its hostile-environment run | [`test_nuclear_gradient.cpp`](../../modules/system/tests/test_nuclear_gradient.cpp) | GRD-EQ-001 against the references for five molecules within $(n+14)\varepsilon_pS+2\varepsilon_p\lvert g\rvert$; exact cases; sum rule; errors shared with the energy and the binary32 overflow refusal |
| `symbolic-derivative-integrals` | [`verify_derivative_integrals.py`](../../tools/symbolic/verify_derivative_integrals.py) | `DRV-TR-001` to `DRV-TR-003` |

Mutation checks made during the implementation (not kept): reversing the
sign of the lowering term of [`DRV-EQ-004`](../formulation/gradients/derivative-integrals.md#drv-eq-004)
failed 1688 checks, reversing the sign of the operator-center term failed
1025 checks of `integrals-derivatives`. In the fix round of the review
(with the kernel-only sum rules and the larger canonical basis): reversing
the sign of the operator-center term failed 8892 checks, 5334 of them
kernel-only sum rules; replacing the factor $n$ of the lowering term by
$n-1$ for $n\ge2$ failed 10305 checks, 9290 of them kernel-only sum rules.
The kernel-only rule therefore fails independently of the element
comparisons, also on elements that are not sampled.

**Precision per type** (measured 2026-12-13, Release, against oracle A;
$\bar I$ the absolute companion of the bound evaluator; largest over each
group).

| Type | Group | Values | max $\lvert\mathrm{err}\rvert/\bar I$ in $\varepsilon_p$ | max err / tolerance | max relative error ($\lvert I\rvert\ge10^{-3}\bar I$) |
| --- | --- | ---: | ---: | ---: | ---: |
| binary32 | one-electron Cartesian | 822 | 8.6 | 1.8e-2 | 9.3e-6 |
| binary32 | one-electron spherical | 807 | 2.7 | 4.9e-3 | 5.4e-6 |
| binary32 | repulsion Cartesian | 8316 | 5.0 | 9.7e-3 | 6.6e-6 |
| binary32 | repulsion spherical | 936 | 0.96 | 1.0e-3 | 3.3e-6 |
| binary64 | one-electron Cartesian | 822 | 4.0 | 8.0e-3 | 1.6e-14 |
| binary64 | one-electron spherical | 807 | 4.0 | 7.8e-3 | 1.5e-14 |
| binary64 | repulsion Cartesian | 8316 | 7.0 | 1.1e-2 | 5.2e-15 |
| binary64 | repulsion spherical | 936 | 1.1 | 1.1e-3 | 8.0e-15 |
| binary128 | one-electron Cartesian | 822 | 4.9 | 7.3e-3 | 5.2e-33 |
| binary128 | one-electron spherical | 807 | 4.9 | 7.2e-3 | 6.6e-33 |
| binary128 | repulsion Cartesian | 8316 | 6.2 | 8.3e-3 | 6.4e-33 |
| binary128 | repulsion spherical | 936 | 0.7 | 6.2e-4 | 1.1e-32 |
| mpfr (256) | one-electron Cartesian | 123 | 2.6 | 2.0e-3 | 8.0e-76 |
| mpfr (256) | one-electron spherical | 123 | 2.6 | 2.0e-3 | 5.2e-76 |
| mpfr (256) | repulsion Cartesian | 120 | 2.0 | 1.3e-3 | 1.4e-76 |
| mpfr (256) | repulsion spherical | 120 | 2.0 | 1.3e-3 | 1.4e-76 |

The ratio $\bar I/\lvert I\rvert$ reaches $10^{11}$ for some derivative
elements (cancellation between the raised and lowered terms and between
contributions), so the relative error is not a useful measure for them; the
errors stay within a few $\varepsilon_p\bar I$ in every type. The sum
rules, measured on the plan's scale $\lvert\sum\rvert/(\varepsilon_p\sum\lvert\cdot\rvert)$,
reach $3.8\times10^{4}$ (binary32), $1.7\times10^{4}$ (binary64),
$4.0\times10^{4}$ (binary128) and 12 (mpfr, the smaller subset): the
entries of a sum carry errors relative to their companions, which can
exceed their magnitudes by those factors, so a fixed multiple of
$\varepsilon_p$ times the magnitudes would not be a valid tolerance; the
tests use the sum of the element tolerances
([design](../design/gradients.md#part-a-clarifications)). The kernel-only
sum rules (review A-04), $\lvert\sum\rvert/(n_{\mathrm{terms}}\varepsilon_p\bar I)$
over every element of every block with bound data of its function kind
(the spherical blocks of the 83 repulsion quartets whose lines are written
in Cartesian functions only, the canonical basis and two others, are not
checked):

| Type | $S$ | $T$ | $V$ + all $W$ | $G$ |
| --- | ---: | ---: | ---: | ---: |
| binary32 | 0.55 | 0.14 | 0.15 | 0.95 |
| binary64 | 0.59 | 0.17 | 0.13 | 0.63 |
| binary128 | 0.55 | 0.16 | 0.25 | 1.13 |
| mpfr (256) | 0.53 | 0.21 | 0.19 | 0.25 |

The tolerance factor is $c=16$, more than 14 times the largest ratio.
The nuclear
repulsion gradient errors are at most $3.0\,\varepsilon_pS$ (binary64),
$1.4$ (binary32), $1.7$ (binary128) and $2.2$ (mpfr 256) in units of
$\varepsilon_p$ times the sum of the magnitudes of its terms.

**Range with $L+1$ (review A-01).** The coefficient tables are formed
rectangular to $(\ell_a+1,\ell_b+3)$ for the one-electron kernel and to
$(\ell_a+1,\ell_b+1)$ for the repulsion pairs and range-checked as formed,
one order beyond the minimal $L+1$
([design](../design/gradients.md#part-a-clarifications), **Range**). So
binary32 may refuse a block whose needed coefficients are in range: two
$\ell=6$ single-primitive shells with exponent 60 on one atom (the shell
with itself) are refused at `Hermite coefficient` although every needed
coefficient is at least $240^{-15}\approx2.0\times10^{-36}$; only the formed
$240^{-16}\approx8.3\times10^{-39}$ is below the range. This is the safe
direction (a refusal, never a wrong number) and is tested as such.

**Size of the test data (review A-05).** The reference data of
`modules/integrals/tests/data` are 3.43 MB (the M2 files 2.30 MB, this
file 1.12 MB), against the guideline of about 1 MB per module of the
[verification README](README.md); the module already exceeded it with M2.
The values cannot be generated by the tests: the oracle is the Python
mpmath route (fourth-order differences of oracle 3, about 25 minutes), and
a C++ generator would either share the production algorithm or duplicate
oracle 3 in C++, in conflict with the independence of the oracle. Kept as
it is (judge decision); reductions (fewer digits, smaller samples) are
possible later without loss of coverage.

**Not in part A.** HF gradients and `mahoqc-scf-gradient` (part B), the
rigid-motion vectors (parts C/D), optimization, frequencies, regression
cases, samples and the PySCF comparison (part E). The
[second reading](#source-fidelity) was pending at the end of part A.

<a id="part-b-implementation-record"></a>
## Implementation record, part B

2026-12-14 JST, M5 part B: the module [`scf_gradient`](../../modules/scf_gradient/include/mahoqc/scf_gradient/scf_gradient.hpp)
(RHF, UHF and ROHF gradients, [`GRD-EQ-002`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-002)
to [`GRD-EQ-007`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-007);
definitions in [`scf_gradient.cpp`](../../modules/scf_gradient/src/scf_gradient.cpp)),
the public spin-Fock builder and the dropped overlap eigenvectors in
[`scf`](../../modules/scf/include/mahoqc/scf/scf.hpp), and the executable
[`mahoqc-scf-gradient`](../../apps/scf_gradient/main.cpp). All four scalar
types, templated; derivative integrals only through the public interface of
`integrals`. ROHF uses the two physical spin Fock matrices,
$\Omega=\sum_{\sigma}P^{\sigma}F^{\sigma}P^{\sigma}$; truncated retained
spaces are supported through [`GRD-EQ-004`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-004)
with the gap failure (owner D3); `not_converged` and every other error leave
no partial results (owner D6). The design points left open are resolved
under [Clarified in implementation, M5 part B](../design/gradients.md#part-b-clarifications);
no formula of the formulation was changed. AI-assisted from the MahoQC
M1–M5 documents; no other quantum chemistry program, its source or its
documentation was consulted; no quantum chemistry library is used.

**Mathematical correctness.** [`verify_hf_gradient.py`](../../tools/symbolic/verify_hf_gradient.py)
(CTest `symbolic-hf-gradient`) checks `GRD-TR-001` to `GRD-TR-003` of the
[derivation](../derivations/gradients/hartree-fock-gradients.md#symbolic-verification)
exactly: the first variation [`GRD-EQ-101`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-101)
→ [`GRD-EQ-102`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-102)
for RHF, UHF and nested ROHF patterns with symbolic integrals; the
energy-weighted forms [`GRD-EQ-106`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-106)
→ [`GRD-EQ-107`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-107)
with the ROHF block combinations of `ROH-EQ-101`; and
[`GRD-EQ-108`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-108)
for a rational overlap family. Fix round: `GRD-TR-004`, the exact
closed-form check of the whole formula planned under
[Mathematical correctness](#mathematical-correctness), on a paired and a
spin-polarized three-AO model with a rotating dropped overlap eigenvector:
[`GRD-EQ-108`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-108)
→ [`GRD-EQ-109`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-109)
→ [`GRD-EQ-004`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-004)
and $\mathrm{d}E/\mathrm{d}\lambda$ equal to
[`GRD-EQ-005`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-005),
in exact rational-function arithmetic; the complement term is nonzero and
needed, and in the spin-polarized model the spin-resolved sum is needed. 48
checks, about 6 s. Deliberate errors in a scratch copy (complement factor 1
instead of 2; denominator $s_j+s_{j'}$; $\Omega$ with $F^{\alpha}$ for both
spins) each failed checks of `GRD-TR-004`.

**Independent oracles B.** [`scf-gradient-test-values.py`](../../tools/reference/scf-gradient-test-values.py)
writes [`gradient-references.json`](../../apps/scf_gradient/tests/gradient-references.json)
(44 KB, ten cases; regenerated in the fix round).

- *B1, energy differences at high precision* (the plan's first oracle, step
  amended in the fix round): every component of every case is the
  fourth-order central difference $D(h)$ of `mahoqc-scf` total energies in
  mpfr at 512 bits with $h=10^{-12}$ bohr, SCF thresholds $e^{9/10}$ (energy
  change) and $e^{4/5}$ (orbital gradient), symmetry disabled, with the
  estimate $\lvert D(h)-D(h/2)\rvert$, and the Richardson value
  $R(h)=(16D(h/2)-D(h))/15$ with the estimate $\lvert R(h)-R(h/2)\rvert$
  (energies at $\pm h/4$ added); the retained count and gap are checked at
  every displaced point. The analytic gradient of `mahoqc-scf-gradient` at
  512 bits with the same thresholds (`analytic_512`) agrees with $D(h)$
  within 1.067 times the estimate in every case (16/15, the ratio of a pure
  $h^{4}$ error to its estimate): at most $7.6\times10^{-49}$ hartree/bohr for
  the regular cases and $1.9\times10^{-48}$ for the two `h4-diffuse` cases;
  and with $R(h)$ within 1.016 times its estimate (64/63, a pure $h^{6}$
  error): at most $5.4\times10^{-74}$ and $3.8\times10^{-73}$. The single
  atom has zero estimates and agrees to $7\times10^{-308}$. Acceptance in the
  generator and the tests: $\lvert a-f\rvert\le4s+10^{-100}$ for both values
  (the floor replaces the earlier $10^{-20}$): far below the estimates of
  every component that does not vanish by symmetry (at least
  $6\times10^{-53}$ for $D(h)$ and $3\times10^{-78}$ for $R(h)$) and far
  above the rounding level, about $10^{-139}$, of the differences of
  components that vanish by symmetry. (The references were generated with a
  floor of $10^{-60}$; the stored data satisfy the floor $10^{-100}$, checked
  on the file, and the generator now uses it, which changes only the
  recorded `floor` field.)
  Generation: 672 SCF runs, about 25 minutes with three processes on a
  loaded host.
- *B2, independent Python energies* (H2 only): the paired-determinant
  energy of H2 in STO-3G from the M2 integrals of `mahoqc-integrals` (no SCF,
  no gradient code), differentiated by the same difference at $h=10^{-12}$
  bohr in mpmath, agrees with `analytic_512` of the bond component to
  $5.7\times10^{-49}$ (1.07 times its estimate $5.3\times10^{-49}$). The UHF/ROHF model
  oracle of the plan (differentiating the directly minimized energy of
  `scf-uhf-oracle.py`) is deferred to part E ([plan](#oracles-b)); the
  open-shell gradients rest on B1 (including the truncated ROHF case), the
  typed differences below and the exact spin-polarized model of
  `GRD-TR-004`.

Cases (bohr, dyadic coordinates, construction in the generator):
`h2-sto3g` (RHF, $D_{\infty h}$), `water-sto3g` (RHF, $C_{2v}$),
`water-distorted-631g` (RHF, $C_s$: O–H 0.98 and 0.94 Å, 101°),
`water-distorted-631gs-cartesian` (RHF, 6-31G* Cartesian $d$),
`ammonia-distorted-631g` (RHF, $C_1$), `oh-tilted-uhf` and `oh-tilted-rohf`
(axis off the coordinate axes), `li-atom-uhf` (zero gradient, $O(3)$), and
`h4-diffuse` (RHF, inline diffuse $s$, one dropped mode;
[clarification B12](../design/gradients.md#part-b-clarifications)), and
`h4-diffuse-cation-rohf` (the same nuclei, basis and cutoff, charge $+1$,
doublet ROHF; fix round: the open-shell complement term).

**Tests.**

| CTest | Program | Checks |
| --- | --- | --- |
| `scf_gradient-typed`, `scf_gradient-typed-mpfr-256`, `-512` | [`test_scf_gradient.cpp`](../../modules/scf_gradient/tests/test_scf_gradient.cpp) | In-process SCF with constructed inline bases: every component of RHF water, UHF and ROHF OH, the truncated h4 model (RHF) and the truncated h4 cation (UHF and ROHF doublets, fix round) against fourth-order differences of the module's own SCF energies (binary64, binary128; in mpfr one direction per atom, that of the largest component); binary32 against binary64 for the same six cases within $4\tau_{\mathrm{orb}}+64e\max(1,g_{\mathrm{scale}})$ (fix round; formerly RHF water within $64\tau_{\mathrm{orb}}$; measured at most $4.8\times10^{-5}$ against limits near $2.5\times10^{-4}$, UHF OH); $\Omega$ against the canonical MO form (RHF) and the symmetrized form of GRD-EQ-106 (UHF, ROHF) within the GRD-EQ-107 bound; $\Omega$ and the gradient unchanged by a rotation within the occupied class; per-term sum rules and the torque; total = sum of the terms bitwise; complement term zero at full rank; RHF = UHF; translation invariance; single atom; covariance defect of finite, axial (with reversal) and orthogonal groups; the gate formula; errors (symmetry defect above the gate, inconsistent problems, retained/dropped gap below the gate on a constructed near-degenerate pair) |
| `scf-typed`, `scf-mpfr-512` | [`test_scf.cpp`](../../modules/scf/tests/test_scf.cpp) | `spin_fock` reproduces the SCF energy parts (RHF, UHF), equal RHF spin Focks, shape error; `dropped` eigenvectors orthonormal and orthogonal to the retained ones |
| `scf_gradient-executable-references-<type>` | [`test_mahoqc_scf_gradient.py`](../../apps/scf_gradient/tests/test_mahoqc_scf_gradient.py) | `h2-sto3g`, `water-sto3g`, both OH cases, `li-atom-uhf`, `h4-diffuse`, `h4-diffuse-cation-rohf`: every component against `analytic_512` (and `analytic_512` against $D(h)$ and $R(h)$); the H2 oracle B2; the five terms sum to the total; per-term and total force sums within $\tau_{\mathrm{sym}}$; the complement term against its 512-bit value and necessary for agreement; `overlap_gap` against its 512-bit value within, and above, `overlap_gap_gate` (null at full rank); symmetry enabled: the same references at the projected geometry, defect within the gate, the working groups $D_{\infty h}$, $O(3)$ |
| `scf_gradient-executable-references-631g-<type>` (mpfr: `long`) | same | The two distorted waters and ammonia; $C_s$: every $z$ component within the gate, every in-plane component resolved |
| `scf_gradient-executable-invariance-<type>` | same | A rigid rotation (a rational orthogonal matrix) and translation rotates the gradient; RHF = UHF for the closed shell |
| `scf_gradient-executable-contract-<type>` (hostile environment of the M3 restart test) | same | Member order (M3 members, then the five gradient members; the diagnostics members including `overlap_gap` and `overlap_gap_gate`), units, shapes, side-car of $\Omega$, input echo equal to `mahoqc-scf`, `gradient_symmetry` threshold, restart from a `mahoqc-scf` and a `mahoqc-scf-gradient` document, `mahoqc-scf` refusing a gradient document; binary64: unknown method and key, an unaccepted threshold key, `not_converged` without side-cars, and the gap failure (`numerical_failure`, null location, no side-car) |
| `symbolic-hf-gradient` | [`verify_hf_gradient.py`](../../tools/symbolic/verify_hf_gradient.py) | `GRD-TR-001` to `GRD-TR-004` |

Types: binary32, binary64, binary128 and mpfr at 256 bits (the typed test
also at 512 bits; the oracle at 512 bits in the generator).

**Tolerances (calibrated, implementation record).** The gradient error of
a converged determinant is first order in the SCF residual. Over every
case, type and symmetry setting, $\max\lvert g-g_{512}\rvert$ is at most
0.36 times the orbital-gradient threshold $\tau_{\mathrm{orb}}$ in effect
(the residual itself is at most 0.97 $\tau_{\mathrm{orb}}$), and at most 2.4
$e\,g_{\mathrm{scale}}$ when the residual is below the rounding level. The
executable tests use $4\tau_{\mathrm{orb}}+64\,e\max(1,g_{\mathrm{scale}})$
(margins 11 and 26), plus $48$ hartree/bohr² times the reported projection
displacement with symmetry enabled. The typed differences use the
difference estimate, the energy noise $6\cdot16e\max(1,\lvert E\rvert)/h$ and
$64\tau_{\mathrm{orb}}$.

**Precision per type** (fix round, 2026-12-14, Release, every case of the
references, references-631g and invariance modes, symmetry enabled and
disabled; the plan's "analytic minus difference" error is
max $\lvert g-D(h)\rvert$, resolved by $D(h)$ down to its truncation error
$1.9\times10^{-48}$, and by $R(h)$ down to $3.8\times10^{-73}$). The last three
columns are the part B measurements (unchanged code paths).

| Type | max $\lvert g-D(h)\rvert$ | max $\lvert g-R(h)\rvert$ | max $\lvert g-g_{512}\rvert$ | / $\tau_{\mathrm{orb}}$ | per-term force sum / $(e\,g_{\mathrm{scale}})$ | symmetry defect / $(e\,g_{\mathrm{scale}})$ | torque / residual |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| binary32 | 1.8e-5 | 1.8e-5 | 1.8e-5 | 0.36 | 23 | 7.4 | 1.03 |
| binary64 | 4.6e-12 | 4.6e-12 | 4.6e-12 | 0.31 | 19 | 3.7 | 0.53 |
| binary128 | 8.4e-26 | 8.4e-26 | 8.4e-26 | 0.20 | 23 | 3.4 | 0.73 |
| mpfr (256) | 1.9e-48 (resolution of $D(h)$) | 4.1e-58 | 4.1e-58 | 0.19 | 22 | 5.3 | 0.69 |

The mpfr maximum, $4.1\times10^{-58}$, is the Cartesian 6-31G* water of the
`long` references-631g mode; the default modes reach $2.2\times10^{-64}$ (OH UHF),
the value recorded before the fix round. The open-shell truncated case
`h4-diffuse-cation-rohf` agrees with `analytic_512` to $4.7\times10^{-6}$,
$4.8\times10^{-15}$, $1.9\times10^{-26}$ and $1.1\times10^{-70}$ in the four
types.

binary32 (owner: measured, not assumed): every case converges with the
defaults, including `h4-diffuse` after the calibration of B12; the largest
error, $1.8\times10^{-5}$ hartree/bohr (ammonia 6-31G), is 0.36
$\tau_{\mathrm{orb}}$ and below the default $\tau_{F,\max}=5.5\times10^{-3}$ by
a factor 300. The symmetry gate factor 256 and the default orbital-gradient
threshold need no change for part B.

Mutation checks (not kept; the source was restored, its SHA-256 compared
with the saved copy, and the build redone). Fix round: the review's
mutation M3, the complement term with $2F^{\alpha}P^{\alpha}$ instead of
$\sum_{\sigma}F^{\sigma}P^{\sigma}$ (passed every part B test before the fix
round), now fails 16 typed checks (the UHF and ROHF truncated h4 cation in
binary64 and binary128) and the executable references mode in binary64 and
binary128 (`h4-diffuse-cation-rohf`, error $1.9\times10^{-3}$
hartree/bohr). Made during the implementation: $\Omega$ built with $F^{\alpha}$ for both
spins failed 30 typed checks and the UHF reference comparison (error
$5\times10^{-3}$ hartree/bohr); the complement term set to zero failed the
h4 reference comparison (error $2.9\times10^{-3}$) and 8 typed checks of
the truncated model plus its nonzero checks.

**Fix round of the part B review (2026-12-14).** Besides the items above:
the typed test no longer writes through `const_cast` to a const object and
lost a stray redeclaration; the torque warning gate is
$\tau_{\mathrm{sym}}\max(1,\text{extent})+16r$ (proposed,
[clarification B6](../design/gradients.md#part-b-clarifications)); the
output writes `overlap_gap` and `overlap_gap_gate` (B8), and a warning for an
eigenvalue near the cutoff is proposed for part D; B12 quotes the M4
messages actually observed, and the M4 metric-gate limitation is an open
item of the [symmetry design](../design/symmetry.md#deferred-open-items);
`hf_gradient` is split into named steps and the SCF driver moved to
`apps/common/` with a shared `main` (B13). `mahoqc-scf` was compared with
the `mahoqc-scf` of `bb48440` (built from `git archive`, Release, binary128
and mpfr) on every M3/M4 `mahoqc-scf` regression input and sample in
binary32, binary64, binary128 and mpfr-256, the restart sample also
restarted as its README describes, plus the usage, missing-method and
missing-basis errors: 151 runs, standard output (apart from the `run`
record and the revision strings of `provenance`), exit status, standard
error and side-car SHA-256 identical in every run.

**Not in part B.** The provider adapters and optimization (part C),
frequencies (part D), regression cases, samples and the PySCF comparison
(part E). The [second reading](#source-fidelity) was pending at the end of part B.

<a id="part-c-implementation-record"></a>
## Implementation record, part C

2026-12-14 JST, M5 part C: the rigid-motion vectors and their
orthonormalization in [`system`](../../modules/system/include/mahoqc/system/rigid_motion.hpp)
(owner D2, judge J2), the module [`optimization`](../../modules/optimization/include/mahoqc/optimization/optimization.hpp)
(provider interface, trust-region BFGS in the projected subspace,
[`OPT-EQ-001`](../formulation/gradients/geometry-optimization.md#opt-eq-001)
to [`OPT-EQ-006`](../formulation/gradients/geometry-optimization.md#opt-eq-006);
definitions in [`optimization.cpp`](../../modules/optimization/src/optimization.cpp)),
the Hartree–Fock adapter and the symmetry constraint in
[`scf_gradient`](../../modules/scf_gradient/include/mahoqc/scf_gradient/optimization_provider.hpp),
the optional input sections of the common reader in
[`io`](../../modules/io/include/mahoqc/io/input.hpp), and the executable
[`mahoqc-optimize`](../../apps/optimize/main.cpp) on the shared SCF driver
([`scf_calculate.hpp`](../../apps/common/scf_calculate.hpp), whose M3 result
writer became the function `add_scf_results`). All four scalar types,
templated; `optimization` links only `core`, `linalg` and `system`. The
design points left open are resolved under
[Clarified in implementation, M5 part C](../design/gradients.md#part-c-clarifications);
no formula of the formulation was changed. AI-assisted from the MahoQC
M1–M5 documents; no other quantum chemistry program, its source or its
documentation was consulted; no quantum chemistry library is used.

**Mathematical correctness.** [`verify_optimization.py`](../../tools/symbolic/verify_optimization.py)
(CTest `symbolic-optimization`) checks `OPT-TR-001` to `OPT-TR-005` of the
[derivation](../derivations/gradients/geometry-optimization.md#symbolic-verification)
exactly: [`OPT-EQ-101`](../derivations/gradients/geometry-optimization.md#opt-eq-101)
→ [`OPT-EQ-103`](../derivations/gradients/geometry-optimization.md#opt-eq-103);
the length of [`OPT-EQ-102`](../derivations/gradients/geometry-optimization.md#opt-eq-102),
its monotonicity and the bracket end; the secant property
[`OPT-EQ-104`](../derivations/gradients/geometry-optimization.md#opt-eq-104)
and symmetry of the update; [`OPT-EQ-105`](../derivations/gradients/geometry-optimization.md#opt-eq-105)
with positivity on exact instances; [`OPT-EQ-106`](../derivations/gradients/geometry-optimization.md#opt-eq-106)
for an orthogonal involution. 18 checks, about 1 s. Two deliberate errors
in a scratch copy failed 5 and 1 checks.

**Independent oracles C.**

- *Synthetic providers* (typed, no SCF; [`test_optimization.cpp`](../../modules/optimization/tests/test_optimization.cpp)):
  closed-form energies of the internuclear distances, invariant under rigid
  motions. The step against [`OPT-EQ-101`](../derivations/gradients/geometry-optimization.md#opt-eq-101)
  ($B=I$, $\mathsf g=(2,0,0)$, $\Delta=1$: $\eta=1$, $\mathsf p=(-1,0,0)$,
  predicted change $-3/2$, derived by hand) and the residual of
  $(\mathsf B+\eta I)\mathsf p=-\mathsf g$; the update against the secant
  property, its symmetry, the embedding $k_0(I-ZZ^{T})$ and the skip; a
  harmonic diatomic from 4 bohr whose rows were derived by hand (boundary
  steps, radii $3/10$, $3/5$, $1$, $1$, the first ratio, three BFGS updates,
  $R_0$ reached in four evaluations); a stiff diatomic whose first step is
  rejected ($\rho\le0$, radius $\lVert\mathsf p\rVert/4$, update applied on the
  rejected point); a Morse diatomic beyond the inflection point (first update
  skipped, step accepted); a triangle of springs with curvatures $10^{2}$, 1
  and $10^{-3}$ (known minimum within the force bound); a Rosenbrock-like
  valley in two distances (10 to 21 evaluations by type); rigid-motion
  invariance (a rational rotation and translation of the start gives the same
  energies along the path and the same internal geometry; the centroid does
  not move); a mirror constraint (every accepted geometry symmetric to
  rounding); the unresolved-energy rule (with $\varepsilon_E$ above every
  predicted change and energies that rise at every evaluation, every step
  whose gradient has $\bar{\mathsf g}_{\mathrm{new}}^{T}\mathsf p\le0$ is
  accepted with `ratio` null and unchanged radius, and a stiff overshoot whose
  projected gradient grows and points along the step is rejected; added after
  the review (C-02): the two cases in which only one condition of the rule
  holds, an overshoot to half the gradient with
  $\bar{\mathsf g}_{\mathrm{new}}^{T}\mathsf p>0$ and a Morse step inward
  whose gradient grows with $\bar{\mathsf g}_{\mathrm{new}}^{T}\mathsf p<0$,
  both accepted with the radius 3/10 unchanged, and the overshoot with a
  constant translational gradient, decided on the projected gradient); the
  convergence test (review C-03: forces passing at row 1 with a predicted
  step above user displacement thresholds of $\tau_{F,\max}/2$ continues and
  ends with all four measures passing; a start at the exact minimum $R_0=3/2$
  stops at row 1 without a step); radius-table rows derived by hand (review
  C-04: harmonic $k=1/8$ from $R=7/4$, Newton step $\lVert\mathsf p\rVert=\sqrt2/16$,
  predicted change $-1/512$: $\rho=3/2$ inside $0.9\Delta$ keeps the radius
  3/10, a raised energy gives $\rho\le0$ and the radius $\sqrt2/64$, a
  prescribed energy gives $\rho=1/10$, accepted with the radius $\sqrt2/64$);
  the boundary step exactly inside the ball ($\lVert\mathsf p\rVert\le\Delta$
  without tolerance); the update skipped for $0<\mathsf y^{T}\mathsf s$ below
  the margin; the energy scale (C18, owner decision 2026-12-14: the same
  harmonic start with $S=1/(8e)$ at the starting point leaves the step
  unresolved, with $S$ large only at the trial point it stays resolved; the
  next trial must exist after acceptance of evaluation 2 in both cases.
  At $R=13/8$ the updated stretch curvature is $1/4$ and the predicted
  change to the minimum is $-1/1024$: row 3 must have a ratio only in the
  first case, detecting a scale frozen at row 1. The large scale gives
  $\varepsilon_E=c_E/8=2$. The reported resolution is exactly $64e$ for $S=4$ and $16e$ for $S=1/4$; a
  negative or nonfinite $S$ is refused); the cap message for one evaluation; a single
  nucleus; the branch warning and the forwarding of provider warnings once;
  the errors (cap with the four measures, provider error with evaluation and
  role, nonfinite energy, trust-radius collapse, coincident nuclei after the
  re-projection, inconsistent settings).
- *H2 bond length* (the plan's oracle): [`optimization-test-values.py`](../../tools/reference/optimization-test-values.py)
  writes [`optimization-references.json`](../../apps/optimize/tests/optimization-references.json):
  the root of the fourth-order difference ($h=10^{-12}$ bohr) of the
  paired-determinant energy of H2 in STO-3G from the 512-bit integrals of
  `mahoqc-integrals` (no SCF, gradient or optimizer), found by the secant
  method in mpmath: $R^{*}=1.345919363991686718609821344234\ldots$ bohr,
  $E''=0.573$ hartree/bohr², error estimate $1.0\times10^{-48}$ bohr. About
  2 s with the Release build. `mahoqc-optimize` reaches it within
  $4.4\times10^{-10}$ bohr (binary64) and $1.6\times10^{-39}$ bohr (mpfr 256),
  symmetry enabled and disabled.
- *Independent gradient at the final point*: `mahoqc-scf-gradient` (verified
  in part B) at every final geometry with symmetry disabled agrees with
  `final_gradient` within the part B tolerance, and its largest component is
  within `max_force` plus that tolerance (water, distorted water, OH UHF and
  ROHF, ammonia symmetric and C1, H2).
- *Energy differences* (water, binary64): the fourth-order difference of
  `mahoqc-scf` energies along the symmetric stretch at the final geometry
  ($h=2^{-10}$ bohr) equals the final gradient along it ($1.256\times10^{-7}$
  hartree/bohr both).
- *Same minimum from other starts*: symmetric and distorted water (Cs kept
  with symmetry, and symmetry disabled from a rotated and translated start),
  OH UHF with and without symmetry, C3v and C1 ammonia: equal energies and
  internal coordinates within the bounds of the force thresholds.

**Tests.**

| CTest | Program | Checks |
| --- | --- | --- |
| `system-rigid_motion` (and hostile environment) | [`test_rigid_motion.cpp`](../../modules/system/tests/test_rigid_motion.cpp) | [`OPT-EQ-001`](../formulation/gradients/geometry-optimization.md#opt-eq-001) and the weighted vectors of [`FRQ-EQ-003`](../formulation/gradients/harmonic-frequencies.md#frq-eq-003) component by component; orthonormality and span; $n_{\mathrm{ext}}=6$, 5, 3; origin independence; the cutoff at nearly linear geometries (squared rotation residual $\tfrac23d^{2}$ against $64e\max(1,\gamma)$: $d^{2}=e$ gives 5, $d^{2}=4096e$ gives 6); errors |
| `optimization-typed` | [`test_optimization.cpp`](../../modules/optimization/tests/test_optimization.cpp) | Synthetic providers above, every type; log triangle soft bond error and evaluations |
| `optimization-module-boundaries` | [`check_module_boundaries.py`](../../modules/optimization/tests/check_module_boundaries.py) | Includes and CMake links of `optimization` (core, linalg, system) and `system` (core, io) |
| `scf_gradient-optimization-provider` | [`test_optimization_provider.cpp`](../../modules/scf_gradient/tests/test_optimization_provider.cpp) | Carried orbitals pass the M3 metric and span checks; ROHF nesting; branch diagnostic 1 and 0 (constructed jump); the constraint symmetric, idempotent, fixed by every operation, rank 3 (C2v water), 1 ($D_{\infty h}$ H2), 0 (atom); the evaluator against a fresh SCF and gradient; the energy scale $\lvert E_1\rvert+\lvert E_2\rvert+E_{\mathrm{nuc}}$ of each SCF result (C18); retained-rank change refused |
| `io-input` | [`test_input.cpp`](../../modules/io/tests/test_input.cpp) | Owned sections: accepted, echoed, refused when not owned, not an object, unknown section name |
| `optimize-executable-small-<type>` | [`test_mahoqc_optimize.py`](../../apps/optimize/tests/test_mahoqc_optimize.py) | H2 with symmetry enabled and disabled against the oracle bond length and the independent gradient; single atom converged at iteration 1, without the symmetric-optimization warning (review C-07) |
| `optimize-executable-water-<type>` (mpfr: `long`) | same | Symmetric water (C2v kept, the symmetric-optimization warning, defect within the cap, final geometry invariant under the kept operations); distorted water with symmetry (Cs kept, the larger group C2v detected with a raised detection distance, [C16](../design/gradients.md#part-c-clarifications)); rotated start without symmetry; energy differences (binary64) |
| `optimize-executable-open-shell-<type>` (mpfr: `long`) | same | OH UHF and ROHF with symmetry (descent to C2v carried), UHF without symmetry, independent gradients |
| `optimize-executable-ammonia-<type>` (binary128 and mpfr: `long`) | same | C3v ammonia and a C1 start without symmetry reach the same minimum |
| `optimize-executable-contract-<type>` (hostile environment) | same | Member order, row keys, units, `final_scf` without `symmetry`, trajectory side-car, thresholds and their defaults, input echo, user settings (angstrom radius), restart from `mahoqc-scf`, an optimize output refused as restart source; `trajectory` last, no step-span warning on loose-threshold H2 at row 1, symmetric warning before final SCF warnings; binary64: the option errors, a force threshold below the orbital-gradient threshold, `frequencies` refused, `optimization` and `max_force` refused by `mahoqc-scf` and `mahoqc-scf-gradient`, the cap (`not_converged`, null location, the four measures, no file written), SCF nonconvergence at the first evaluation with its prefix |
| `symbolic-optimization` | [`verify_optimization.py`](../../tools/symbolic/verify_optimization.py) | `OPT-TR-001` to `OPT-TR-005` |

Types: binary32, binary64, binary128 and mpfr at 256 bits.

**Calibration of the energy resolution.** The rule is
$\varepsilon_E=16e\max(1,S)$ with
$S=\lvert E_1\rvert+\lvert E_2\rvert+E_{\mathrm{nuc}}$ (owner decision of
2026-12-14 on review C-01,
[C18](../design/gradients.md#part-c-clarifications)). [`optimization-energy-noise.py`](../../tools/reference/optimization-energy-noise.py)
`--set all` supplied the earlier **empirical printed-energy proxy** below.
It takes Decimal differences of JSON energies (including the references),
not exact reconstructed working-type energies or optimizer subtractions.
Each line has 21 points $\mathsf r_j=\mathsf r_0+j\delta\mathsf d$, $j=0,\ldots,20$.
The parameter increment is $\delta=2^{-10}$ bohr along the specified non-unit
integer direction $\mathsf d$; Cartesian spacing is $\delta\lVert\mathsf d\rVert$.
For each line
(slightly distorted near-equilibrium structures, symmetry disabled, default
thresholds), the proxy is the largest absolute error in adjacent energy
differences against reference energies with tightened thresholds: water RHF and OH UHF (doublet)
in STO-3G in all four types against mpfr at 512 bits, and HCN RHF, NH2 UHF
(doublet), CH2O RHF and C2H4 RHF in 6-31G in binary32 and binary64 against
binary128. The denominator fixes $S$ at the first reference point per line,
not the optimizer's accepted step start (unchanged on rejection). Here $e$
is spacing at one; HF components are spin totals. The table gives the
proxy, its ratio to $e\max(1,S)$, the margin $16/\text{ratio}$, and for comparison the ratio to
$e\max(1,\lvert E\rvert)$ of the earlier rule (Release build of the
corrected tree, `nice -n 19`, 6.0 min for both sets).

| Line | $S/\lvert E\rvert$ | Type | Proxy (hartree) | Ratio to $e\max(1,S)$ | Margin to 16 | Ratio to $e\max(1,\lvert E\rvert)$ |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| water RHF, STO-3G | 2.25 | binary32 | 4.8e-5 | 2.38 | 6.7 | 5.4 |
| | | binary64 | 1.6e-13 | 4.37 | 3.7 | 9.8 |
| | | binary128 | 1.2e-31 | 3.72 | 4.3 | 8.4 |
| | | mpfr (256) | 8.6e-75 | 2.96 | 5.4 | 6.6 |
| OH UHF, STO-3G | 2.05 | binary32 | 4.6e-5 | 2.54 | 6.3 | 5.2 |
| | | binary64 | 8.7e-14 | 2.59 | 6.2 | 5.3 |
| | | binary128 | 1.1e-31 | 3.59 | 4.5 | 7.4 |
| | | mpfr (256) | 5.2e-75 | 1.99 | 8.0 | 4.1 |
| HCN RHF, 6-31G | 2.71 | binary32 | 1.09e-4 | 3.64 | 4.4 | 9.9 |
| | | binary64 | 2.6e-13 | 4.59 | 3.5 | 12.4 |
| NH2 UHF, 6-31G | 2.28 | binary32 | 5.0e-5 | 3.30 | 4.9 | 7.5 |
| | | binary64 | 1.6e-13 | 5.77 | 2.8 | 13.2 |
| CH2O RHF, 6-31G | 2.82 | binary32 | 1.50e-4 | 3.92 | 4.1 | 11.0 |
| | | binary64 | 3.3e-13 | 4.66 | 3.4 | 13.1 |
| C2H4 RHF, 6-31G | 3.36 | binary32 | 2.42e-4 | 7.75 | 2.1 | 26.1 |
| | | binary64 | 2.5e-13 | 4.27 | 3.7 | 14.4 |

The former normalization gave peak ratios of about 9.8 in STO-3G and
26.1 (binary32) and 14.4 (binary64) in 6-31G. With the component scale,
observed ratios were about 1.99–7.75. The smallest margins to 16 were
about 2.1 (C2H4, binary32) and about 2.8 (NH2, binary64), not guaranteed
lower bounds. For
binary32 water in STO-3G, $\varepsilon_E=3.2\times10^{-4}$ hartree
($S=168.6$ hartree). Typed tests: `test_energy_scale` of
[`test_optimization.cpp`](../../modules/optimization/tests/test_optimization.cpp)
(the classification follows the scale of the point the step starts from,
not of the trial point; the reported value is $16e\max(1,S)$ of the final
evaluation; a negative or nonfinite scale refused) and the evaluator check
of [`test_optimization_provider.cpp`](../../modules/scf_gradient/tests/test_optimization_provider.cpp)
($S$ of each SCF result); the executable contract test checks the reported
`energy_resolution` against the components of `final_energy`. Mutations
(scratch build, file restored after each): $\lvert E\rvert$ in place of
$S$ in the classification, the trial point's $S$, $\lvert E\rvert$ in the
reported value, and $S$ without $\max(1,\cdot)$ are each caught; the
unresolved-band mutations of review C-02 ("or" replaced by "and", the
unprojected trial gradient) are still caught.

**Precision per type** (Release, the optimizations of the executable tests;
evaluations per run, final measures, and binary32 against binary64 at the
optimized geometries as the owner asked: energy, gradient, and the largest
coordinate difference after optimal superposition).

| Run | evaluations b32 / b64 / b128 | $\lvert E_{32}-E_{64}\rvert$ | $\max\lvert g_{32}-g_{64}\rvert$ | coordinates 32–64 | coordinates 64–128 |
| --- | --- | ---: | ---: | ---: | ---: |
| water, C2v | 4 / 7 / 11 | 1.1e-5 | 1.6e-3 | 1.9e-3 | 1.1e-7 |
| water, C1 start, symmetry off | 4 / 10 / 13 | 2.1e-5 | 2.5e-3 | 5.4e-3 | 2.6e-8 |
| OH UHF | 4 / 7 / 9 | 1.6e-5 | 2.9e-3 | 2.4e-3 | 9.7e-10 |
| OH ROHF | 4 / 7 / 9 | 2.8e-5 | 2.8e-3 | 2.3e-3 | 7.5e-10 |
| ammonia, C3v | 3 / 8 / 13 | 9.8e-6 | 9.1e-4 | 2.6e-3 | 4.3e-7 |
| ammonia, C1 start, symmetry off | 6 / 12 / 20 | 4.3e-5 | 3.5e-3 | 6.0e-3 | 8.1e-7 |
| H2 | 4 / 7 / 9 | 1.2e-5 | 3.7e-3 | 3.3e-3 | 2.2e-10 |

binary32 (owner: measured, not assumed): every run converges with the
defaults in 3 to 6 evaluations; the largest geometry difference from binary64
is about $6.0\times10^{-3}$ bohr, below the default $\tau_{D,\max}=2.2\times10^{-2}$,
and the largest energy difference about $4.3\times10^{-5}$ hartree. The peak
binary32 gradient difference from binary64 at convergence is about $3.7\times10^{-3}$
hartree/bohr because each type stops at its own threshold
($\tau_{F,\max}=5.5\times10^{-3}$). Proposed binary32 budget (the measured
values, review C-06): with the default thresholds, convergence in at most 6
evaluations on these molecules, geometry within $6.0\times10^{-3}$ bohr of
binary64 (below $\tau_{D,\max}=2.2\times10^{-2}$), energy within
$4.3\times10^{-5}$ hartree, gradient within $3.7\times10^{-3}$ hartree/bohr;
these figures do not bound errors on soft modes ([C19](../design/gradients.md#c19)).
The owner decides on the budget with the other thresholds. The mpfr water runs take 16 (C2v) and 19 (C1 start)
evaluations and 38 to 73 s (Release, loaded host; about 28 s at light load in
the first part C measurement), the
mpfr ammonia runs 18 and 29, so the mpfr water, open-shell and ammonia modes
are `long`.

Re-measured after the owner's energy-resolution decision (C18, 2026-12-14)
with an own scratch script over the same seven runs in all four types, and
with a scratch build that differs only in returning $\lvert E\rvert$ as the
energy scale (the earlier rule): both give the evaluation counts of the
table (mpfr: 16, 19, 11, 11, 18, 29, 10 in the order of the table) and the
same binary32–binary64 and binary64–binary128 differences to the digits
shown; on these molecules the larger resolution changes no decision that
alters the path length.

**Soft modes ([C19](../design/gradients.md#c19)).** Judge option A of
2026-12-15 supersedes owner option D of 2026-12-14. At binary32 defaults
`test_soft_and_stiff` stops after 7 evaluations with about **0.52 bohr**
absolute bond-length error for the triangle's 0–2 spring ($10^{-3}$
hartree/bohr²). Record the error and evaluation count per type, not an
expected failure. The discarded warning missed this case: mixed steps can
span the space without accurately modeling soft curvature. Rank can vary
with tiny asymmetric step components and would flag even an exact stiff
start without steps. Small force and small predicted next step do not bound
remaining displacement. Compare reoptimized geometries as described in the
[manual](../manual/mahoqc-optimize.md#limits-per-scalar-type).

**Identity of `mahoqc-scf` and `mahoqc-scf-gradient`.** Both were compared
with the executables of `0b78ec5` (built from `git archive`, Release,
binary128 and mpfr) on every `mahoqc-scf` input of the M3 and M4 regression
cases and samples (36 inputs), each run by both programs in binary32,
binary64, binary128 and mpfr-256: 288 comparisons (576 runs), standard output (apart
from the `run` record, the source revision and the MPLAPACK revision string
of `provenance`), exit status, standard error and side-car SHA-256 identical
in every comparison, 812 side-car files included (56 comparisons are the
identical error documents of the seven cases that expect a failure).
Re-checked after the review fixes (which touch the shared SCF driver and
`io`): executables of `0b78ec5` built again from `git archive` (Release, all
four types) against the corrected tree, every `input.json` of
`regressions/` and `samples/` M000003 and M000004 (39 inputs, including the
three `mahoqc-symmetry` inputs, which both programs refuse identically), four
types, both programs: 312 comparisons, 0 differences (same exclusions; 80
comparisons are identical error documents; 812 side-car files per side).

**Not in part C.** The `frequencies` module and `mahoqc-frequencies` (part
D), regression cases, samples and the PySCF comparison (part E). The
[second reading](#source-fidelity) was pending at the end of part C.

<a id="part-d-implementation-record"></a>
## Implementation record, part D

2026-12-15, working tree on `236b22a`, Pi openai/gpt-6.3-astra. This is
not milestone closure. Two independent tool transcriptions of 84 masses
from the same PDF text layer were byte-identical. The
[page map and attribution](../../modules/system/data/isotopes/most-abundant-isotopes.provenance.json)
record **not human-checked**. A separate AI image check confirmed all
84 selections and compared Table I: 77 identical strings, six rounded
values and one terminal-zero difference. The AI reviewer reported 17 image
matches including exact Table A digits for H, He, N, O, F, Si and P.
These are reports of separate runs, not human verification. The [checker](../../tools/check-isotope-data.py)
checks metadata, the digest, element order, symbols and rounded mass numbers,
not the choice of the most abundant isotope from the original pages.
As a text-layer spot check, the mass digits for H through Ne matched
the corresponding element lines on AME2020 pp. 030003-2, -6 and -8.
This shares the transcribers' extraction source, not the page images.

- [Symbolic checks](../../tools/symbolic/verify_frequencies.py): rigid motions
  on a three-site quartic energy, the weighted cross term and Taylor
  coefficients. These do not establish correctness of electronic gradients.
- [Typed tests](../../modules/frequencies/tests/test_frequencies.cpp): a
  longitudinal spring with unequal masses and both curvature signs, two
  springs on a line and at right angles, free bends, external rank and
  residuals. An energy jump at one sign fails slope, equal jumps at both
  signs fail curvature and zero continuity fails overlap. The provider also
  checks order, reference reuse and error propagation. All four types passed.
- [Executable tests](../../apps/frequencies/tests/test_frequencies.py): H2
  mass doubling on the identical Cartesian Hessian, side-car hashes, table
  bypass, invalid masses and steps, one atom and missing Tc mass. The
  [water and OH regression inputs](../../regressions/M000005/README.md) drive
  the stationary-point invariants.
  They check external blocks, translation sums, symmetry, orthonormality,
  mode counts, signs and sensitivity to a 0.01 bohr step (the two-run
  water refinement is `long`; default coverage retains the water invariants).

<a id="frequency-self-references"></a>
### Frequency self references

2026-12-16, Pi openai/gpt-6.3-astra. The [two cases](../../regressions/M000005/README.md)
use binary64 only. These absolute margins detect changes on the same branch
at the same step; they are not accuracy bounds or cross-type budgets.

- Compare every Cartesian Hessian entry, including near zeros. With the
  [default thresholds](../design/gradients.md#thresholds), 32 times the
  orbital-gradient threshold divided by the step is about 1.91e-6 in
  atomic units. Round up to 2e-6 hartree per bohr squared. This uses the
  gradient-noise model of [FRQ-EQ-106](../derivations/gradients/harmonic-frequencies.md#frq-eq-106),
  allowing for two runs and an empirical factor of 16 for SCF response.
- For these distinct positive modes, a representative soft spring of 0.1
  hartree per bohr squared gives a fractional frequency scale of 1e-5
  (half the fractional curvature change, [FRQ-EQ-107](../derivations/gradients/harmonic-frequencies.md#frq-eq-107)).
  At up to 4500 inverse centimeters, double 0.045 for projection and rounding
  and round up to 0.1 inverse centimeters. The equivalent harmonic energy
  allowance rounds up to 5e-7 hartree using the [conversion factor](../design/units-and-constants.md#derived-conversion-factors).
- Require exact displacement, external and imaginary counts. Do not compare
  iteration counts or mode columns: eigensolver signs are arbitrary.

[Speed measurements](../design/regression-harness.md#measuring-the-speed),
2026-12-16: Intel Core i5-9600, GCC 15.2.0 Release with binary128 and MPFR,
one BLAS thread, nice 19, one-minute load 3.51–3.58. Serial CTest CPU seconds
including children were 1.34, 1.39, 1.34 for water and 0.69, 0.69, 0.69 for OH.
Both maxima are below 7 seconds: `fast`, neither borderline.

### Producer acceptance checks

Require signed absolute unit-spring wavenumbers from reduced mass 2/3 and
SI constants, H-1 mass and conversion, prescribed nonzero skew and symmetry
defects, each displacement sign before either evaluation, and a real excited
H2 overlap refusal. Contrast initial and displaced rank loss, including zero.
Check exact replay of explicit step tokens and reject corrupt case echoes,
limits and files. Force a late rename failure with and without previous files;
compare published bytes to a control and check temporary cleanup. Earlier
failures must preserve old files without publishing even restart archives.

[Boundary tests](../../apps/frequencies/tests/test_boundaries.py) use a
binary64 H2 control (288-byte Hessian), a directory blocking the mode rename,
a prior sentinel and a restart followed by curvature failure. The
[harness tests](../../apps/frequencies/tests/test_harness.py) exercise scalar
substitution, stored-file rejection and same-type comparison. In the typed
spring test, the independent SI quotient gives 268800.42916256668 inverse
centimeters in magnitude (115-digit decimal arithmetic with CODATA 2022);
H-1 gives 1837.152646829765 electron masses. Allow 128 spacings divided by
the step for the subtracted spring and two small eigensolves, eight spacings
for mass scaling and text round trips. A synthetic derivative with just one
transverse entry of 2 has half-difference 1 and x-reflection defect 2 after
symmetrization. This passes the longitudinal checks by construction.

### Step and branch calibration

GCC Release, OpenBLAS one thread, MPLAPACK `f1575f6`, default SCF settings,
STO-3G. At the binary64 optimized geometries (water RHF, OH UHF) and
[H2](../../regressions/molecules/h2.xyz) (RHF), the following are the
maximum Hessian asymmetry in hartree per bohr squared at the default step,
and maximum change in wavenumber in inverse centimeters on halving it.
These are observations, not error bounds. Wider precision resolves residual
forces at a geometry optimized only in binary64.

| System | binary32 | binary64 | binary128 | MPFR 256 | MPFR 512 |
| --- | --- | --- | --- | --- | --- |
| Water | 3.74e-4, 5.23 | 1.35e-8, 7.27e-5 | 6.46e-18, 4.90e-15 | — | — |
| OH | 1.32e-5, 2.36 | 4.04e-12, 1.08e-4 | 1.16e-25, 1.01e-13 | — | — |
| H2 | 8.05e-7, 4.53 | 6.54e-13, 1.94e-4 | 8.08e-28, 1.81e-13 | 5.86e-59, 5.41e-35 | 8.00e-117, 1.59e-73 |

Binary32 maximum absolute differences from binary64 at its default step,
Hessian entry and wavenumber in the same units:

| System | 0.01 bohr | 0.02 bohr | 0.0372 bohr | default |
| --- | --- | --- | --- | --- |
| Water | 1.45e-3, 2.48 | 6.92e-4, 2.60 | 6.98e-4, 2.46 | 6.93e-4, 2.36 |
| OH | 1.37e-3, 4.63 | 4.60e-4, 1.57 | 1.12e-3, 3.69 | 1.10e-3, 3.68 |
| H2 | 8.15e-5, 0.399 | 3.32e-4, 1.73 | 1.15e-3, 5.99 | 1.15e-3, 6.00 |

Smaller steps improve H2 but not uniformly water or OH. Keep the default step. For these three STO-3G examples alone on matching
branches at each type's default, the empirical binary32 versus binary64
envelope is 0.002 hartree per bohr squared maximum absolute entry difference
and 10 inverse centimeters maximum matched wavenumber difference. It is not
a general bound, runtime test, self-reference margin or external tolerance. At default steps the largest slope and curvature ratios were
0.667 and 0.0168 and the smallest overlap exceeded 0.9999. At 0.01 bohr
in binary64, the initial curvature ratios were 1.669, 1.406 and 0.820 for
H2, OH and water. This motivated the [fourth-derivative scale](../design/gradients.md#branch-consistency),
not a change in the C18 energy resolution or J1 checks. The new ratios at
that step were 0.417, 0.353 and 0.206 respectively.

A repeat with the same branch and each type's default gave maximum entry
and matched mode differences of 0.00115435 and 5.998 (rounded up), both H2.
These calibration choices do not require new factors. With symmetry off,
binary32 H2 at 1.3515625 bohr succeeds near the origin. A shift of 32770
bohr changes the represented default displacement from about 0.037162725
to 0.0390625; the resolution test rejects it, as it does a step of 0.006
at separation 1.34375 shifted by 16386. This is not a proof of translation
invariance in finite precision.

Compressed binary64 H2 at 1 bohr (RHF/STO-3G, symmetry off) gives about
9642.3223 inverse centimeters at default. Steps 0.005, 0.01 and 0.02 bohr
fail the coordinate 2 curvature consistency check on the pair (ratios about
2.053, 2.055 and 2.056). A smooth fourth-order residual can grow at the
same rate as the gate. Do not infer a switch or tune the gate to compression.
At 1.4 bohr the fixed excited pair in `sigma_u+` instead fails the first
unblocked overlap check. Neither finite overlap nor longitudinal energy
probes certify identity or all mixed derivatives.

### Physical checks in binary64

The water modes were 2170.046, 4140.002 and 4391.067 inverse centimeters,
all distinct. Assigning a constructed 2 u mass to atom 1 gave 1902.909,
3099.848 and 4276.400 with an identical Hessian file. For OH the UHF
stretch was 4064.947; ROHF at the same geometry gave 4086.714. The
external coupling and curvature maxima (hartree per bohr squared per
electron mass) were 8.84e-13 and 3.53e-12 for water, 5.19e-16 and
3.40e-11 for UHF OH. The Cartesian symmetry defects were 1.81e-11 and
1.27e-13 hartree per bohr squared. The relocated installation reproduced
both sample spectra.

At the [methane geometry](../../regressions/molecules/methane.xyz),
RHF/STO-3G gave tetrahedral multiplicities 3, 2, 1, 3 near 1693, 1909,
3458 and 3714 inverse centimeters (spread within each multiplet below
6e-8 inverse centimeters and Hessian symmetry defect 1.65e-11 hartree per
bohr squared). This was a symmetry check: the geometry gave the expected
non-stationarity warning. H2 at 4 bohr gave one negative wavenumber
(−1636.327 inverse centimeters) and both warnings. The off-symmetry H2
run had null defect and accepted an SCF-file restart. A He atom with the
cutoff just below its sole overlap eigenvalue warned of the unresolved
cutoff distance without a rank change.

### Directional energy oracle

For H2 and optimized water (RHF/STO-3G, symmetry off, MPFR 512), compare
central differences of gradients at the default step and half that step.
Richardson extrapolation (four times the finer result minus the coarser,
divided by three) changed a Cartesian entry from the default by at most
4.08e-77 and 2.01e-77 hartree per bohr squared, respectively.
Independently use the SCF total energy, displacing along a vector whose
zero-based component $i$ is $((7i+3)\bmod 5)-2$. At parameter steps
1e-22 and 5e-23 bohr the second energy differences differed from the
extrapolated Hessian quadratic form by 9.26e-45 and 2.32e-45 for H2,
3.96e-43 and 9.89e-44 for water. Extrapolating these energy differences
as well reduced the discrepancies to 1.65e-89 and 3.80e-77. This checks
one direction per molecule, not every matrix entry against energy differences.

No external quantum chemistry comparison was performed in part D.

<a id="part-e"></a>
## Implementation record, part E (2026-12-16)

[Five binary64 cases](../../regressions/M000005/README.md) supplement
the two frequency cases. The scope is deliberately smaller than the
candidate list: RHF water, UHF and ROHF OH gradients; symmetric RHF water
and symmetry-off UHF OH optimizations. Wider-type, failure and model
coverage remains in the executable and typed tests, not additional
self references. The corresponding [samples](#samples) run independently.

The clean GCC Release producer `de5cb5b` (CODATA2022) supplied the new
references through `update-reference`. The [harness](../design/regression-harness.md#self-reference)
checks echoed defaults, diagnostic limits and atom order. Neither the
harness nor the [external check](#black-box-comparison-plan) changes a
MahoQC executable. For these small systems use one rounded-up SCF energy
gate (5e-12 hartree), doubled for separate optimization stops. For gradients
use 5e-10 hartree/bohr (32 orbital gates rounded up), four times that for
individual cancelling terms. For optimization use two maximum force and
predicted displacement gates rounded up (5e-7 hartree/bohr and 2e-6 bohr),
not a bound on distance to a general minimum. Compare all Cartesian
components in the original frame; compare spin counts and dropped-mode
counts exactly. Do not compare trajectories. Clang Release on the same host
reproduced every selected real component of all five GCC references with
zero observed difference. This does not establish a bound for other backends.
These checks detect changes only.

[Speed measurement](../design/regression-harness.md#measuring-the-speed),
2026-12-16: Core i5-9600, GCC 15.2.0 Release with binary128 and MPFR,
OpenBLAS 0.3.32, one thread, nice 19, one-minute load 3.87–3.95.
Three separate single-test CTest runs per case; user plus system CPU seconds
including children. Every maximum is below the 10 s `fast` ceiling.

| Case | Run 1 | Run 2 | Run 3 | Maximum |
| --- | ---: | ---: | ---: | ---: |
| `grad-rhf-water-sto3g` | 0.18 | 0.18 | 0.19 | 0.19 |
| `grad-uhf-oh-sto3g` | 0.16 | 0.16 | 0.17 | 0.17 |
| `grad-rohf-oh-sto3g` | 0.16 | 0.16 | 0.16 | 0.16 |
| `opt-rhf-water-sto3g` | 0.73 | 0.71 | 0.73 | 0.73 |
| `opt-uhf-oh-sto3g` | 0.37 | 0.38 | 0.38 | 0.38 |

**Independent open-shell slopes** ([oracle B](#oracles-b)). Run
[`scf-uhf-oracle.py`](../../tools/reference/scf-uhf-oracle.py) with the
`mahoqc-integrals` executable, `--bits 256 --oh-slopes` and `--method uhf`
or `--method rohf`. At 1.85 bohr compare the H z component in the binary64
regression run (the shared XYZ rounds to the model separation to working
precision). Units: hartree/bohr. Both step changes and finer-step errors
are below 1e-9; no PySCF result enters this check.

| Method | Slope at step 1e-5 | Slope at step 5e-6 | Analytic | Absolute error vs finer |
| --- | ---: | ---: | ---: | ---: |
| UHF | −0.04316634828328818 | −0.04316634825739662 | −0.04316634824773477 | 9.66e-12 |
| ROHF | −0.04231001129177319 | −0.04231001126617640 | −0.04231001125776263 | 8.41e-12 |

The [black-box comparison](#black-box-comparison-plan) is separate from
these checks. Local registered CTest passed in GCC sanitizer Debug and
Clang Release (313 each), and GCC sanitizer Debug and Release with both
wide types (476 each). The archive comparison covered all 198 declared
case/type combinations, the additional unmodified binary64 Zn2 input and
20 samples: identical results and 358 side-cars after excluding the `run`
record and source revision. This is not CI or scientific sign-off.

<a id="part-e-review-checks"></a>
### Part E review checks

The [harness tests](../../tests/test_regression_tools.py) use copied cases
and a replay executable to separate stored-file failures from live output
checks. They cover missing diagnostics, atom order and unselected side-cars
(including a one-bit density change), plus direct geometry comparisons
without a case. The [manual checker tests](../../tests/test_check_manual.py)
cover scope and literal ranges. The seven-program inventory now has 519
paths: four trust-radius children replace two spurious paths under
`optimization.model name`. This is the static scan, not a complete C++ parse.

Scoped [manual](../manual/README.md) checks with GCC Release included steps
2–7 of the walkthrough, the symmetry flags for the water and OH examples,
and H2 with valid basis data but missing isotope data (I/O error without
mass overrides, success with both masses supplied). For binary32, binary64,
binary128 and MPFR 256 respectively, the constrained [water optimization](../../samples/M000005/opt-rhf-water-sto3g/README.md)
took 4, 9, 13 and 18 evaluations. The default [H2](../../regressions/molecules/h2.xyz)
RHF/STO-3G frequency steps were about 0.0372, 0.000244, 7.45e-9 and
1.29e-19 bohr. These illustrate different stopping and differencing settings,
not a rounding-error budget or a milestone-wide manual certification.
