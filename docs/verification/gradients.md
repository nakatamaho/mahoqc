# Verification plan for gradients, geometry optimization and frequencies

Plan for M5 (2026-12-13), **proposed**. The
[implementation record of part A](#part-a-implementation-record) (derivative
integrals and the nuclear repulsion gradient) and the
[implementation record of part B](#part-b-implementation-record) (RHF, UHF
and ROHF gradients and `mahoqc-scf-gradient`) follow the plan. It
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

SymPy programs under `tools/symbolic/` (implemented where marked; the others
planned, names provisional), each
with the header required by [`AGENTS.md`](../../AGENTS.md) (source and target
equation IDs, assumptions, derivation document), exact arithmetic and
differences simplified to zero:

| Program | Transformations checked |
| --- | --- |
| [`verify_derivative_integrals.py`](../../tools/symbolic/verify_derivative_integrals.py) (implemented, part A; see the [implementation record](#part-a-implementation-record)) | [`DRV-EQ-101`](../derivations/gradients/derivative-integrals.md#drv-eq-101) for $a_x\le4$; [`DRV-EQ-105`](../derivations/gradients/derivative-integrals.md#drv-eq-105) from the integral form of $F_n$; [`DRV-EQ-107`](../derivations/gradients/derivative-integrals.md#drv-eq-107) and [`DRV-EQ-108`](../derivations/gradients/derivative-integrals.md#drv-eq-108) for one-dimensional overlap and kinetic factors with symbolic centers and exponents |
| [`verify_hf_gradient.py`](../../tools/symbolic/verify_hf_gradient.py) (implemented, part B; see the [implementation record](#part-b-implementation-record)) | [`GRD-EQ-101`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-101) → [`GRD-EQ-102`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-102); [`GRD-EQ-106`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-106) → [`GRD-EQ-107`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-107) for RHF, UHF and nested ROHF occupation patterns with symbolic Fock entries; [`GRD-EQ-108`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-108) for a rational one-parameter overlap family; the whole gradient on closed-form models (`GRD-TR-004`, below) |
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
  model oracle is deferred to part E (judge decision on the part B review):
  in part B the open-shell gradients are covered by oracle B1 (open-shell
  cases including a truncated ROHF case), the typed energy differences, and
  the exact spin-polarized model of `GRD-TR-004`; part E adds the
  independent open-shell comparison together with the black-box comparison.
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
cases, samples and the PySCF comparison (part E). Source fidelity (second
reader) is still pending.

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
(part E). Source fidelity (second reader) is still pending.
