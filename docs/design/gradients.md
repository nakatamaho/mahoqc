# The `scf_gradient`, `optimization` and `frequencies` modules, `mahoqc-scf-gradient`, `mahoqc-optimize` and `mahoqc-frequencies`

Status: **proposed** (M5 documents, 2026-12-13). The owner decisions of
2026-12-11 (Q1–Q9) and of 2026-12-13 (D1–D8) are binding and are marked
"owner". Every other choice in this document is **(proposed)** and listed in
[Owner decisions and proposals](#owner-decisions-and-proposals). The
mathematics is defined in the formulation documents
[`derivative-integrals.md`](../formulation/gradients/derivative-integrals.md),
[`hartree-fock-gradients.md`](../formulation/gradients/hartree-fock-gradients.md),
[`geometry-optimization.md`](../formulation/gradients/geometry-optimization.md)
and [`harmonic-frequencies.md`](../formulation/gradients/harmonic-frequencies.md);
this document does not redefine it. Evidence to collect is in the
[verification plan](../verification/gradients.md).

<a id="parts"></a>
## Parts and order

| Part | Content | Depends on |
| --- | --- | --- |
| A | Derivative integrals ([`DRV-EQ-001`](../formulation/gradients/derivative-integrals.md#drv-eq-001)–[`DRV-EQ-008`](../formulation/gradients/derivative-integrals.md#drv-eq-008)) and the nuclear repulsion gradient ([`GRD-EQ-001`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-001)); independent Python reference | M1, M2 |
| B | RHF, UHF, ROHF gradients ([`GRD-EQ-002`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-002)–[`GRD-EQ-007`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-007)); `mahoqc-scf-gradient` | A, M3, M4 |
| C | `optimization` provider interface and trust-region BFGS ([`OPT-EQ-001`](../formulation/gradients/geometry-optimization.md#opt-eq-001)–[`OPT-EQ-006`](../formulation/gradients/geometry-optimization.md#opt-eq-006)); `mahoqc-optimize` | B |
| D | `frequencies` provider interface, finite-difference Hessian and harmonic analysis ([`FRQ-EQ-001`](../formulation/gradients/harmonic-frequencies.md#frq-eq-001)–[`FRQ-EQ-005`](../formulation/gradients/harmonic-frequencies.md#frq-eq-005)); isotope data format; `mahoqc-frequencies` | B; the rigid-motion vectors in `system` |
| E | Regression cases, samples, black-box comparison with PySCF (owner) | A–D |

Each part verifies its own layer before the next part freezes references,
as in M3. Parts C and D are independent of each other; each module defines
its own provider interface, and the rigid-motion vectors used by both are
added to `system` by whichever of the two parts is implemented first.

<a id="modules"></a>
## Modules and dependencies

Owner (2026-12-11): the Hartree–Fock gradient module is `scf_gradient`, in
layer 3 of the [architecture](architecture.md#modules). Owner (D2,
2026-12-13): geometry optimization and harmonic analysis are method
independent and live in two modules of layer 2, `optimization` (Cartesian
trust-region BFGS, used by `mahoqc-optimize`) and `frequencies`
(finite-difference Hessian of gradients, mass weighting, projection and
harmonic analysis, used by `mahoqc-frequencies`). They do not depend on
each other; each depends only on `core`, `linalg` and `system`. The
rigid-motion (translation and rotation) vectors used by both live in
`system`. Each module defines its own provider interface for what it needs
([below](#provider)): energy and gradient for `optimization`, gradient for
`frequencies`; `scf_gradient` supplies a Hartree–Fock adapter for each.
Judge decision of 2026-12-13 (J1): the `frequencies` provider returns the
energy as well as the gradient, both required, so that the branch checks
of part D always run; the overlap check runs whenever the provider
supplies `continuity` (always for HF). Judge decision of 2026-12-13 (J2): the
orthonormalization of the rigid-motion vectors is also in `system`, by
modified Gram–Schmidt on plain arrays, so that `system` keeps its
dependencies `core` and `io` and does not depend on `linalg`
([below](#rigid-motion-vectors)).
Later gradient milestones (M10, M11, M16, M18) supply their own adapters
and reuse both modules unchanged. Owner (D1, 2026-12-13): the
derivative-integral kernels are part of the public interface of
`integrals`, because the M2 Hermite machinery is private to that module and
a module may use another only through its public headers. The other
additions to existing modules are (proposed).

| Target | Direct dependencies | Role in M5 |
| --- | --- | --- |
| `integrals` (extended, owner D1) | unchanged: `core`, `linalg`, `system`, `basis` | Public derivative kernels for shell pairs and quartets (below) |
| `system` (extended; rigid-motion vectors owner D2, their orthonormalization judge J2, the rest proposed) | unchanged: `core`, `io` (no `linalg`; the M5 additions use plain arrays, judge J2) | Nuclear repulsion gradient; rigid-motion (translation and rotation) vectors of a geometry and their orthonormalization ([below](#rigid-motion-vectors)); reader of the isotope-mass data file |
| `scf` (extended, proposed) | unchanged: `core`, `linalg` | Public spin-Fock builder from given spin densities (the existing private contraction, no new mathematics) |
| `optimization` (new, layer 2, owner D2) | `core`, `linalg`, `system` | Energy-and-gradient provider interface; trust-region BFGS optimizer |
| `frequencies` (new, layer 2, owner D2) | `core`, `linalg`, `system` | Gradient provider interface; finite-difference Hessian with branch checks; mass resolution; mass weighting, projection and harmonic analysis |
| `scf_gradient` (layer 3) | `core`, `linalg`, `system`, `basis`, `integrals`, `symmetry`, `scf`, `optimization`, `frequencies` | HF gradient; Hartree–Fock adapters to the provider interfaces of `optimization` and `frequencies` on one common evaluator (carried-orbital guess, retained-rank and branch diagnostics, symmetry policy of each evaluation) |
| `mahoqc-scf-gradient` | `core`, `io`, `linalg`, `system`, `basis`, `integrals`, `symmetry`, `scf`, `scf_gradient` | JSON, side-cars, numerical context, data files, dispatch |
| `mahoqc-optimize` | the dependencies of `mahoqc-scf-gradient` and `optimization` | As above; build the HF adapter and the [symmetry constraint](#symmetry-constraint), run `optimization`, write its results |
| `mahoqc-frequencies` | the dependencies of `mahoqc-scf-gradient` and `frequencies` | As above; build the HF adapter and the [symmetry operations](#symmetry-constraint), run `frequencies`, write its results |

Neither `optimization` nor `frequencies` depends on `symmetry`, `integrals`,
`scf`, `io` or the other of the two. What each needs from a symmetric run is
passed to it as plain linear algebra
([symmetry constraint](#symmetry-constraint)); masses and the rigid-motion
vectors come from `system`.

<a id="derivative-integrals"></a>
## Derivative integrals (part A)

Owner: raising and lowering on the M2 McMurchie–Davidson route.

- **Kernels (public interface of `integrals`, owner D1; names and block
  layout proposed).** `integrals::one_electron_derivative_block<Real>`
  returns, for one shell pair, the overlap and kinetic derivatives at each of
  the two centers and the basis-function part of the attraction for every
  nucleus, for $\iota=x,y,z$; `integrals::attraction_center_derivative_block<Real>`
  returns the operator-center term [`DRV-EQ-006`](../formulation/gradients/derivative-integrals.md#drv-eq-006)
  for one shell pair and one nucleus; `integrals::repulsion_derivative_block<Real>`
  returns the derivatives at each of the four centers of one shell quartet.
  Blocks are in [M2 ordering](integrals.md#ordering) with two extra
  leading axes (center slot, direction) varying slowest. Cartesian blocks are
  formed first and transformed to solid harmonics on the original indices by
  [`GBS-EQ-016`](../formulation/basis/gaussian-basis.md#gbs-eq-016) and
  [`GBS-EQ-017`](../formulation/basis/gaussian-basis.md#gbs-eq-017).
- **Reuse.** Raised and lowered primitives use the existing
  coefficients $E$ (one more step of [`HER-EQ-005`](../formulation/integrals/molecular-integrals.md#her-eq-005)
  and [`HER-EQ-006`](../formulation/integrals/molecular-integrals.md#her-eq-006)),
  the existing Hermite Coulomb recurrences with one more order, and the
  existing Boys function at order $L+1$. No new recurrence is introduced.
- **All centers explicitly (proposed).** Every center derivative is
  evaluated, including the last center of each pair or quartet and the
  operator center. The translational sum rules
  [`DRV-EQ-008`](../formulation/gradients/derivative-integrals.md#drv-eq-008)
  are never used to obtain a derivative; they remain checks. Using them to
  save work is deferred.
- **No stored derivative tensors (proposed).** One-electron derivative
  matrices for all $3N_{\mathrm{nuc}}$ coordinates ($O(N_{\mathrm{nuc}}K^{2})$
  memory) may be stored. Derivative ERIs are never stored: `scf_gradient`
  loops over shell quartets in the M2 canonical order, requests the block and
  contracts it immediately with the HF two-particle weights of
  [`GRD-EQ-002`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-002)
  built from the densities. The full ERI tensor of M3 is still held for the
  SCF and for rebuilding the Fock matrices.
- **Permutational symmetry.** The quartet loop may visit only the canonical
  quartets of M2 and weight them by their multiplicity, because the HF
  weights have the same eight-fold symmetry as the integrals. This is a
  property of the contraction, not a new formula; the weight of each
  canonical quartet is checked against the full loop in tests.
- **Range.** The [M2 range rules](integrals.md#range-of-the-scalar-type) apply
  with $L$ increased by one. A derivative block that would overflow or
  underflow under those rules is reported in the same way as an M2 block.

<a id="gradient"></a>
## Hartree–Fock gradient (part B)

**Typed API (proposed).** `scf_gradient::hf_gradient<Real>(const GradientProblem<Real>&)`
returns `Gradient<Real>`. `GradientProblem` holds views of the molecule,
the resolved basis (one function kind), the `scf::ScfResult` of the converged
determinant, the method, and the overlap cutoff in effect. `Gradient` holds
`total` and the five terms of [`GRD-EQ-005`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-005)
(`nuclear_repulsion`, `one_electron`, `two_electron`, `overlap`,
`truncation`) as $3\times N_{\mathrm{nuc}}$ matrices (direction fastest),
the energy-weighted density, and the diagnostics below. All arithmetic in
`Real` and the active numerical context; no `double` staging.

**Steps.**

1. Rebuild the physical spin Fock matrices $F^{\sigma}$ from the returned
   spin densities with the public `scf` builder (RHF: one Fock; ROHF: the two
   spin Focks, not $F_{\mathrm R}$).
2. Form $\Omega=\sum_{\sigma}P^{\sigma}F^{\sigma}P^{\sigma}$
   ([`GRD-EQ-003`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-003))
   with `linalg` products; symmetrize by triangle averaging.
3. Nuclear term from `system`; one-electron and overlap terms from the
   one-electron derivative matrices; two-electron term from the quartet loop.
4. If overlap modes were dropped, form the complement term
   [`GRD-EQ-004`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-004)
   from the overlap eigenvectors of [`SCF-EQ-002`](../formulation/scf/hartree-fock.md#scf-eq-002)
   (recomputed with `scf::reduce_overlap` in the same type, so that the
   retained and dropped sets are those of the SCF). Owner (D3, 2026-12-13):
   gradients are supported for truncated retained spaces through this term,
   and the gap failure is kept. If the gap
   $\min_{j\in\mathrm{ret},j'\in\mathrm{drop}}(s_j-s_{j'})$ is below
   $64e\max(1,s_{\max})$ (gate value proposed) the result is
   `numerical_failure`, because
   [`GRD-AS-002`](../derivations/gradients/hartree-fock-gradients.md#grd-as-002)
   cannot be resolved in the working precision. A warning is emitted whenever
   the term is nonzero.
5. Sum the terms in the fixed order nuclear, one-electron, two-electron,
   overlap, complement.

**Diagnostics (proposed).** The net force $\sum_A\mathbf g_A$ and net torque
$\sum_A(\mathbf R_A-\mathbf o)\times\mathbf g_A$ about the centroid are
reported with the term scale $g_{\mathrm{scale}}$, the largest absolute
component among the five terms. They are not used to correct the gradient.
A warning is emitted if the net force exceeds the gate $\tau_{\mathrm{sym}}$
of the [threshold table](#thresholds), or the net torque exceeds
$\tau_{\mathrm{sym}}\max(1,\max_A\lVert\mathbf R_A-\mathbf o\rVert)$
where the torque rule applies ([`GRD-EQ-006`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-006)).

**Convergence of the determinant.** The gradient uses the M3 thresholds in
effect; the gradient error is first order in the residual
([accuracy note](../derivations/gradients/hartree-fock-gradients.md#accuracy-at-finite-convergence)).
(proposed) No tighter default is introduced for the gradient executables;
the [verification plan](../verification/gradients.md#precision-per-type)
measures the resulting gradient error per type, and the force thresholds
below are required to exceed the orbital-gradient threshold.

<a id="provider"></a>
## Provider interfaces

Owner (D2, 2026-12-13): each of `optimization` and `frequencies` defines its
own provider interface for what it needs, energy and gradient for
`optimization` and gradient for `frequencies`; `scf_gradient` supplies the
adapters. The interfaces are method independent; the Hartree–Fock
specifics stay in `scf_gradient`. The types and members below are
(proposed).

<a id="provider-interface"></a>
### Interfaces in `optimization` and `frequencies` (proposed)

`optimization::Provider<Real>` and `frequencies::Provider<Real>` are value
types holding callbacks and constants; neither module sees how an energy or
a gradient is computed. The two types are declared separately, each in its
own module, with the members below, so that neither module depends on the
other.

- `evaluate(geometry, start)`: energy and gradient at a geometry, both from
  the same evaluation and both required, in either module (for
  `frequencies` by judge decision J1 of 2026-12-13; see the
  [branch checks](#branch-consistency)). `geometry` is a $3\times N_{\mathrm{nuc}}$ matrix in
  bohr in the atom order and frame of the input molecule; `start` is the
  index of an earlier evaluation from which the provider may carry its
  internal state, or none for the first evaluation. The optimizer passes
  the accepted point the step starts from; the Hessian driver passes the
  reference evaluation for every displaced point. Returns
  the module's own `Evaluation<Real>` with `energy` (hartree), `gradient`
  ($3\times N_{\mathrm{nuc}}$, hartree per bohr), `continuity` (optional
  value in $[0,1]$, the smallest overlap between the state found and the
  state carried from `start`; null when the method has none),
  `symmetry_defect` (optional, already checked by the provider),
  `inner_iterations` (integer work count, the SCF iterations for HF) and
  `warnings` (strings forwarded to the output). An error of the provider
  is an error of the run; the calling module adds the evaluation index and
  role to its message and does not retry.
- `gradient_noise`: the scale $\varepsilon_g$ of the noise in a gradient
  component (for HF the orbital-gradient threshold in effect). In
  `optimization` it is the floor of the force thresholds; in `frequencies`
  it enters the branch checks.
- `molecule`: the `system` molecule (elements, charge, multiplicity) whose
  geometry is varied; used by `optimization` for the nucleus-coincidence
  check and by `frequencies` for masses.

Both modules apply the gate $1/\sqrt2$ to `continuity` ([branch
diagnostic](#provider-hf) below) and are otherwise ignorant of its meaning.
Synthetic providers built from closed-form energies or gradients implement
the same interfaces for the typed tests
([verification](../verification/gradients.md#oracles-c)).

<a id="rigid-motion-vectors"></a>
### Rigid-motion vectors in `system`

Owner (D2, 2026-12-13): the translation and rotation vectors used by both
modules live in `system`. Judge decision of 2026-12-13 (J2): `system`
stays free of `linalg`, as [`system.md`](system.md) states; its M5
functions take and return plain arrays, in the form `system.md` uses for
positions. A stacked $3N_{\mathrm{nuc}}$ vector is a
`std::vector<std::array<Real, 3>>` with one element per nucleus in input
order; the caller converts to `linalg` containers at its boundary. The
same holds for the (proposed) nuclear repulsion gradient
[`GRD-EQ-001`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-001),
returned as a `std::vector<std::array<Real, 3>>`.

(proposed) `system::rigid_motion_vectors<Real>(positions, weights, origin)`,
with `positions` a `std::vector<std::array<Real, 3>>`, `weights` a
`std::vector<Real>` and `origin` a `std::array<Real, 3>`, returns the six
stacked vectors $(\mathsf t_{\iota})_A=c_A\mathbf e_{\iota}$
and $(\mathsf w_{\iota})_A=c_A\mathbf e_{\iota}\times(\mathbf R_A-\mathbf o)$
as a `std::array` of six stacked vectors, in the order
$\mathsf t_x,\mathsf t_y,\mathsf t_z,\mathsf w_x,\mathsf w_y,\mathsf w_z$,
with per-nucleus weights $c_A>0$ and
origin $\mathbf o$ given by the caller: unit weights and the centroid give
[`OPT-EQ-001`](../formulation/gradients/geometry-optimization.md#opt-eq-001)
for `optimization`; $c_A=\sqrt{M_A}$ and the center of mass give
[`FRQ-EQ-003`](../formulation/gradients/harmonic-frequencies.md#frq-eq-003)
for `frequencies`.

Judge decision of 2026-12-13 (J2): the orthonormalization is in `system`
as well, one implementation with one documented cutoff, called by
`optimization` and `frequencies` with their own weights and origin.
(proposed) `system::orthonormal_rigid_motion_basis<Real>(positions, weights, origin)`
forms the six vectors $\mathsf v_1,\ldots,\mathsf v_6$ above in the order
stated and applies modified Gram–Schmidt twice, with no eigendecomposition:

1. Set $\gamma=\max_j\lVert\mathsf v_j\rVert^{2}$ and the cutoff
   $\tau_{\mathrm{rm}}=64e\max(1,\gamma)$ (value proposed), $e$ the spacing
   at one of `Real` ([thresholds](#thresholds)).
2. For $j=1,\ldots,6$: copy $\mathsf r\leftarrow\mathsf v_j$; subtract,
   one accepted vector at a time, $\mathsf r\leftarrow\mathsf r-\mathsf q_i(\mathsf q_i^{T}\mathsf r)$
   for all accepted $\mathsf q_i$ in acceptance order; repeat this pass once
   (the second pass removes the components reintroduced by rounding in the
   first). If $\lVert\mathsf r\rVert^{2}>\tau_{\mathrm{rm}}$, accept
   $\mathsf q=\mathsf r/\lVert\mathsf r\rVert$; otherwise discard
   $\mathsf v_j$ and continue with the next vector.
3. Return the accepted vectors (a `std::vector` of stacked vectors) and
   their number $n_{\mathrm{ext}}$: 6 for a nonlinear geometry, 5 for a
   linear one, 3 for one nucleus (span and rank decision below).

No new mathematics is introduced in `system`.

**Span and rank decision.** This procedure replaces the earlier
description (eigendecomposition of the $6\times6$ Gram matrix $G$ of the
six vectors, keeping the eigenvalues above $64e\max(1,\gamma_{\max})$,
$\gamma_{\max}$ the largest eigenvalue). The two agree as follows.

- *Exact arithmetic.* Gram–Schmidt accepts $\mathsf v_j$ exactly when it
  is not in the span of $\mathsf v_1,\ldots,\mathsf v_{j-1}$, so the
  accepted vectors span $\operatorname{span}\{\mathsf v_j\}$ and their
  number is $\operatorname{rank}G$: the same span and the same rank.
- *Structure.* Both callers pass the $c_A^{2}$-weighted center as origin
  (the centroid for unit weights, the center of mass for $c_A=\sqrt{M_A}$),
  so $\sum_Ac_A^{2}(\mathbf R_A-\mathbf o)=\mathbf 0$ and every translation
  is orthogonal to every rotation. Then
  $G=\operatorname{diag}(\sigma\mathbf 1_3,\mathsf I)$ with
  $\sigma=\sum_Ac_A^{2}$ and the weighted inertia tensor
  $\mathsf I=\sum_Ac_A^{2}(\lvert\mathbf d_A\rvert^{2}\mathbf 1-\mathbf d_A\mathbf d_A^{T})$,
  $\mathbf d_A=\mathbf R_A-\mathbf o$. The translations are accepted with
  squared residual $\sigma$, an eigenvalue of $G$, in both descriptions.
  The squared rotation residuals are the pivots of the Cholesky
  factorization of $\mathsf I$ in the order $x,y,z$ (each pivot the squared
  distance of the rotation vector from the span of the earlier accepted
  ones). $\operatorname{rank}\mathsf I$ is 3 for a nonlinear geometry, 2
  for a linear one (null vector along the axis) and 0 for one nucleus, so
  $n_{\mathrm{ext}}=6$, 5, 3 under either description.
- *Scale.* $\gamma=\max(\sigma,\max_{\iota}\mathsf I_{\iota\iota})$ and
  $\gamma_{\max}=\max(\sigma,\lambda_{\max}(\mathsf I))$ with
  $\lambda_{\max}(\mathsf I)\le\operatorname{tr}\mathsf I$, hence
  $\gamma\le\gamma_{\max}\le3\gamma$: the two cutoffs differ by at most a
  factor 3.
- *Near the cutoff.* A squared distance from the span of other vectors is
  at least the smallest eigenvalue $\lambda_{\min}$ of their joint Gram
  matrix, and $\lambda_{\min}\ge\lambda_{\min}(\mathsf I)$ by eigenvalue
  interlacing. So a rotation discarded by Gram–Schmidt
  ($\text{pivot}\le64e\max(1,\gamma)$) implies
  $\lambda_{\min}(\mathsf I)\le64e\max(1,\gamma_{\max})$: the eigenvalue
  test discards a direction as well, and in the exact cases above the
  same number. The converse can fail only when
  $\lambda_{\min}(\mathsf I)$ lies at or below the eigenvalue cutoff while
  the pivot exceeds the Gram–Schmidt cutoff, that is, for a geometry that
  is linear to working precision relative to $\gamma$, where either rank
  is an acceptable numerical rank.

The verification checks the decision at a constructed nearly linear
geometry ([verification](../verification/gradients.md#implementation-correctness)).

<a id="symmetry-constraint"></a>
### Symmetry constraint (proposed)

Neither `optimization` nor `frequencies` depends on `symmetry`. When
symmetry is enabled the executable builds, with the public interface of
`symmetry`, the plain linear-algebra data of the fixed working group at the
projected starting geometry that its module needs. `mahoqc-optimize` passes
an `optimization::SymmetryConstraint<Real>`: the center $\mathbf o$ and the
orthogonal projector $\Pi_{\mathrm{sym}}$
($3N_{\mathrm{nuc}}\times3N_{\mathrm{nuc}}$) onto symmetric Cartesian
displacements. Fixed-action re-projection of a geometry
([`SYM-EQ-002`](../formulation/symmetry/point-groups.md#sym-eq-002)) is then
$\mathsf r\leftarrow\mathbf o+\Pi_{\mathrm{sym}}(\mathsf r-\mathbf o)$ in
stacked form, and gradient projection is $\Pi_{\mathrm{sym}}\mathsf g$.
`mahoqc-frequencies` passes `frequencies::SymmetryOperations<Real>`: the
Cartesian operations $T_g$ (atom permutation and $3\times3$ orthogonal
matrix; generators for continuous groups), used for the Hessian defect.
These are linear algebra on given matrices; no group theory is repeated in
either module. Without symmetry the data are absent.

<a id="provider-hf"></a>
### Hartree–Fock adapters in `scf_gradient` (proposed)

`scf_gradient::make_optimization_provider<Real>(...)` returns an
`optimization::Provider<Real>` and
`scf_gradient::make_frequencies_provider<Real>(...)` a
`frequencies::Provider<Real>`. Both adapt one common Hartree–Fock evaluator
(the "provider" below) that evaluates the SCF energy and gradient
at a geometry; the frequencies adapter always returns the energy as well,
so that every branch check of part D runs for Hartree–Fock. The evaluator
keeps basis, method, thresholds, symmetry policy and numerical context
fixed. It owns the integral evaluation at each geometry
and keeps the converged orbitals of each evaluation, keyed by index, for
later `start` arguments.

- **First evaluation.** Uses the input guess (core or a validated M3
  restart).
- **Later evaluations (proposed).** Start from the occupied orbitals of
  evaluation `start`, carried to the new geometry: project each occupied
  block into the new retained span with $\Pi_S=XX^{T}S$ and orthonormalize it
  in the new metric by the symmetric (Löwdin) procedure,
  $C\leftarrow C(C^{T}SC)^{-1/2}$. For ROHF orthonormalize the closed block
  first, then remove its span from the open block and orthonormalize that,
  so that nesting is kept. UHF blocks are treated separately. This is an
  internal guess of the provider; the M3 file restart, which refuses repair,
  is unchanged. With symmetry enabled the carried orbitals keep their labels,
  because $\Pi_S$ and the metric are invariant under the fixed group.
- **Branch diagnostic (proposed).** After convergence the provider reports,
  for each spin, the smallest singular value $\varsigma_{\min}$ of
  $C_{\mathrm{new,occ}}^{T}SC_{\mathrm{guess,occ}}$ (both in the new metric).
  The smaller of the per-spin values is returned as `continuity`.
  When $\varsigma_{\min}<1/\sqrt2$, some occupied direction kept less than
  half its weight and the branch may have changed. In the optimizer this
  is a warning (a branch change between accepted points shows up in the
  energy and the ratio test). In the Hessian driver it is
  `numerical_failure` together with the
  [consistency checks](#branch-consistency) of part D, because a single
  column from another branch makes $\mathsf D$ a mixture of two surfaces
  and the frequencies wrong.
- **Retained rank (owner D3: failure kept).** If the retained or dropped
  count differs from the first evaluation, the result is
  `numerical_failure` with both counts, because the energy surface is
  discontinuous there
  ([`GRD-AS-002`](../derivations/gradients/hartree-fock-gradients.md#grd-as-002)).
- **Symmetry.** Each evaluation applies the symmetry policy of
  [symmetry interaction](#symmetry-interaction-proposed), checks the
  gradient symmetry defect against $\tau_{\mathrm{sym}}$ and returns it;
  detection of a strictly larger group at a later geometry is returned as a
  warning.

<a id="optimizer"></a>
## Optimizer (part C)

Owner: Cartesian BFGS with a trust region; convergence on the largest and
RMS force and displacement; no internal coordinates, constraints or
transition states; implemented in `optimization` (D2, 2026-12-13). All
parameters below are (proposed).

**Typed API (proposed).** `optimization::optimize<Real>(const Provider<Real>&, const OptimizationSettings<Real>&, const std::optional<SymmetryConstraint<Real>>&)`
returns `OptimizationResult<Real>` (iteration rows, final geometry, final
evaluation, trajectory, convergence measures). The starting geometry is
that of the provider's molecule. `OptimizationSettings` holds the
thresholds of the [table](#thresholds), the trust-region constants, $k_0$
and the evaluation cap.

**Subspace.** At each accepted geometry build, with the
[rigid-motion vectors](#rigid-motion-vectors) of `system`, the external vectors of
[`OPT-EQ-001`](../formulation/gradients/geometry-optimization.md#opt-eq-001)
in orthonormal form (unit weights, centroid; the cutoff
$\tau_{\mathrm{rm}}$ is that of `system`), and form $\Pi$ of
[`OPT-EQ-002`](../formulation/gradients/geometry-optimization.md#opt-eq-002)
together with an orthonormal basis $Z$ of its range (eigenvectors of $\Pi$
with eigenvalue above $1/2$; the eigenvalues of the projector are 0 or 1
to rounding). All model computations use reduced
coordinates in $Z$. A single nucleus has an empty search space: the run
evaluates one gradient and returns converged at iteration 1.

**Initial matrix.** $\mathsf B_0=k_0I$ with $k_0=1/2$ hartree per bohr
squared, a magnitude typical of stretching and bending curvatures; the input
may override $k_0$. A scaled identity commutes with every group action, so
symmetric runs stay symmetric ([`OPT-EQ-106`](../derivations/gradients/geometry-optimization.md#opt-eq-106)).

**Step.** Diagonalize $Z^{T}\mathsf BZ$ with `linalg::symmetric_eigen`. If
the Newton step fits, take it; otherwise find $\eta$ of
[`OPT-EQ-101`](../derivations/gradients/geometry-optimization.md#opt-eq-101)
by bisection on $[0,\lVert\bar{\mathsf g}\rVert/\Delta]$ until the bracket
is below $8e$ times its upper end or 200 halvings, whichever is first, and
take the step of the upper end (which lies inside the ball). Fail with
`numerical_failure` if a reduced eigenvalue of $\mathsf B$ is not positive
(it cannot be in exact arithmetic).

**Ratio, acceptance and radius.** Let $\Delta E$ be the actual change and
$\Delta m<0$ the predicted change. Let
$\varepsilon_E=c_Ee\max(1,\lvert E\rvert)$ be the energy resolution, with the
provisional prefactor $c_E=16$; part C calibrates $c_E$ from the energy noise
measured along displacement lines in every type. For binary32 water
($\lvert E\rvert\approx75$ hartree) a review measurement found a
point-to-point energy noise of about $4\times10^{-5}$ to $7\times10^{-5}$
hartree, against $1.4\times10^{-4}$ for $c_E=16$ and $2.3\times10^{-3}$ for
the earlier draft's prefactor 256, which disabled the ratio test long before
convergence. Let $\bar{\mathsf g}$ and
$\bar{\mathsf g}_{\mathrm{new}}$ be the projected gradients at the current and
the trial point, both projected with the current $\Pi$.

| Condition | Action |
| --- | --- |
| $\lvert\Delta m\rvert\le\varepsilon_E$ (energy unresolved) | Accept only if $\bar{\mathsf g}_{\mathrm{new}}^{T}\mathsf p\le0$ or $\lVert\bar{\mathsf g}_{\mathrm{new}}\rVert\le\lVert\bar{\mathsf g}\rVert$; otherwise reject and set $\Delta\leftarrow\lVert\mathsf p\rVert/4$. $\rho$ reported as `null`; radius unchanged on acceptance. The energy change is never used as the acceptance criterion in this regime |
| $\rho\le0$ (energy did not decrease) | Reject; $\Delta\leftarrow\lVert\mathsf p\rVert/4$ |
| $0<\rho<1/4$ | Accept; $\Delta\leftarrow\lVert\mathsf p\rVert/4$ |
| $1/4\le\rho\le3/4$, or $\rho>3/4$ with $\lVert\mathsf p\rVert<0.9\Delta$ | Accept; radius unchanged |
| $\rho>3/4$ and $\lVert\mathsf p\rVert\ge0.9\Delta$ | Accept; $\Delta\leftarrow\min(2\Delta,\Delta_{\max})$ |

Defaults: $\Delta_0=0.3$ bohr, $\Delta_{\max}=1$ bohr, both overridable. If
$\Delta$ falls below $\tau_{D,\max}/16$ while the force tests fail, the
result is `numerical_failure` ("trust radius collapsed"): the energy and the
gradient are then inconsistent at resolvable step lengths.

**Update.** After every evaluated trial point, accepted or rejected, form
$\mathsf s$ and $\mathsf y$ in the reduced coordinates of the point the step
started from and apply [`OPT-EQ-005`](../formulation/gradients/geometry-optimization.md#opt-eq-005)
when $\mathsf y^{T}\mathsf s>\sqrt e\lVert\mathsf y\rVert\lVert\mathsf s\rVert$;
otherwise skip and record `skipped`. $\mathsf B$ is stored in full Cartesian
form, $3N_{\mathrm{nuc}}\times3N_{\mathrm{nuc}}$, as $Z\mathsf B_{\mathrm{red}}Z^{T}$
plus $k_0(I-ZZ^{T})$, so that a change of $\Pi$ between geometries keeps a
positive-definite matrix on the new range.

**Symmetry projection.** With the [symmetry constraint](#symmetry-constraint),
as specified in [symmetry interaction](#symmetry-interaction-proposed).

**Convergence and cap.** [`OPT-EQ-006`](../formulation/gradients/geometry-optimization.md#opt-eq-006)
with the thresholds of the [table](#thresholds), evaluated after every
accepted point, with the predicted step computed from the current
$\mathsf B$ and $\Delta$. The cap counts energy-and-gradient evaluations,
default 100 for every type. Exhausting it is `not_converged`.

<a id="hessian-and-frequencies"></a>
## Finite-difference Hessian and harmonic analysis (part D)

Owner: Hessian by finite differences of analytic gradients; mass-weighted
Hessian with translations and rotations projected out; masses of the most
abundant isotope (2026-12-11); neutral-atom masses (D4, 2026-12-13);
implemented in `frequencies` (D2, 2026-12-13).

**Typed API (proposed).** `frequencies::finite_difference_hessian<Real>(const Provider<Real>&, Real h, ...)`
performs steps 1–3 and returns the Hessian, the asymmetry, the reference
evaluation and the branch-check record;
`frequencies::harmonic_analysis<Real>(hessian, masses, geometry, ...)`
performs steps 4–5 and needs no provider, so that a Hessian from another
source (a later analytic Hessian) can be analysed by the same code.
`frequencies::resolve_masses<Real>(molecule, overrides, table)` applies
the per-atom overrides and the isotope table read by `system`.

0. (proposed) Resolve masses during input validation, before the
   reference evaluation: input override per atom, else the isotope table.
   The table is read only if some atom has no override. Until the isotope
   data are imported no table is installed; the run then behaves as with
   an empty table, and an atom without override is `invalid_input` at
   `frequencies.masses` naming the atom and its element and stating that
   no isotope table is installed. After the import the same error names
   an element absent from the table. No SCF runs before masses are
   resolved ([errors](#validation-and-errors)).
1. Evaluate the reference energy and gradient at the input geometry with
   the input's symmetry policy (projected geometry when enabled).
2. (proposed) Evaluate the $6N_{\mathrm{nuc}}$ displaced gradients in the
   fixed order: atom, then $x,y,z$, then $+h$ before $-h$, each with
   symmetry **disabled** and starting from the reference orbitals carried to
   the displaced geometry. No displaced evaluation uses another displaced
   result. Translational or point-group redundancy of displacements is not
   exploited (deferred).
3. Form $\mathsf D$, $\mathsf H$ and $a_{\mathsf H}$ of
   [`FRQ-EQ-001`](../formulation/gradients/harmonic-frequencies.md#frq-eq-001),
   and apply the [branch checks](#branch-consistency) below; a failed check
   is `numerical_failure`.
4. With the masses resolved in step 0, form
   $\mathsf H_{\mathrm{mw}}$, build, with the
   [rigid-motion vectors](#rigid-motion-vectors) of `system`, the external vectors of
   [`FRQ-EQ-003`](../formulation/gradients/harmonic-frequencies.md#frq-eq-003)
   in orthonormal form (weights $\sqrt{M_A}$, center of mass, the cutoff
   of `system`), and
   diagonalize $Z_{\mathrm{int}}^{T}\mathsf H_{\mathrm{mw}}Z_{\mathrm{int}}$.
5. Report $n_{\mathrm{ext}}$, the harmonic quanta and wavenumbers of
   [`FRQ-EQ-005`](../formulation/gradients/harmonic-frequencies.md#frq-eq-005)
   in ascending order of $\theta_k$, and the external residual
   $\lVert(I-\Pi^{\mathrm{mw}}_{\mathrm{ext}})\mathsf H_{\mathrm{mw}}\Pi^{\mathrm{mw}}_{\mathrm{ext}}\rVert_{\max}$
   together with $\max_k\lvert(\Pi^{\mathrm{mw}}_{\mathrm{ext}}\mathsf H_{\mathrm{mw}}\Pi^{\mathrm{mw}}_{\mathrm{ext}})\rvert$
   as diagnostics of residual external curvature.
6. (proposed) Warn when the projected reference gradient exceeds the default
   $\tau_{F,\max}$ ("frequencies at a non-stationary geometry") and when any
   $\theta_k<0$ (count of imaginary modes).

<a id="branch-consistency"></a>
### Branch checks of the displaced evaluations (proposed)

M3 re-occupies by aufbau at every iteration, and displaced evaluations run
without symmetry. If the reference determinant is not the aufbau state of
the unconstrained problem (for example a symmetry-blocked state with
per-species occupations), a displaced SCF can relax to another branch. Such
a column is detected with numbers already computed: the energies
$E_0$, $E_{k}^{\pm}=E(\mathsf r_0\pm h\mathbf e_k)$ and the gradients
$\mathsf g_0$, $\mathsf g_k^{\pm}$. Let $\varepsilon_E$ be the energy
resolution defined for the [optimizer](#optimizer) (the same formula,
evaluated in `frequencies`), $\varepsilon_g$ the provider's
`gradient_noise` (for HF the orbital-gradient threshold in effect), and
$t_k=\lvert g^{+}_{k,k}-2g_{0,k}+g^{-}_{k,k}\rvert$, where $g^{\pm}_{k,k}$ is
component $k$ of $\mathsf g_k^{\pm}$, so that $t_k/h^{2}$ estimates the third
derivative of the energy along coordinate $k$. On one smooth branch Taylor
expansion gives the leading terms $h^{3}E'''/3$ and $h^{4}E''''/12$ of the
two residuals below. For every coordinate $k$:

- **Slope check.** $\lvert E_k^{+}-E_k^{-}-2hg_{0,k}\rvert\le\tfrac h2t_k+4\varepsilon_E+4h\varepsilon_g$.
- **Curvature check.** $\lvert E_k^{+}+E_k^{-}-2E_0-h^{2}\mathsf D_{kk}\rvert\le16\varepsilon_E+4h\varepsilon_g+\tfrac14K_4h^{4}$,
  with $K_4=1$ hartree per bohr⁴ (provisional).
- **Overlap check.** `continuity` $\ge1/\sqrt2$ for every displaced
  evaluation whose provider returns it (for HF $\varsigma_{\min}$,
  [provider](#provider-hf)).

The slope and curvature checks need the energies. By judge decision J1 of
2026-12-13 the `frequencies` provider returns the energy as well as the
gradient, both required; the slope and curvature checks always run, and
there is no path that skips them. The overlap check runs whenever the
provider supplies `continuity` (always for HF).

The factors are proposed and calibrated in part D on the regression set;
a branch change typically moves the energy by many orders of magnitude more
than these gates. The output reports the largest ratio of each residual to
its gate. The alternative of refusing a reference occupation that is not
the unconstrained aufbau state was not chosen, because it would forbid
frequencies for legitimate symmetry-blocked states whose displaced runs
stay on the branch.

<a id="isotope-mass-data"></a>
### Isotope mass data

Owner (D4 and D5, 2026-12-13): the default mass of an element is the mass
of the neutral atom of its most abundant isotope. The repository stores, per
element, only the mass number of that isotope and its atomic mass from
[Wang et al. (2021)](../references/bibliography.md#wang-2021) (AME2020,
Table I and Table A), redistributed under CC BY 3.0 with attribution.
[Meija et al. (2016)](../references/bibliography.md#meija-2016) (CC BY-NC-ND
4.0) is cited as the basis of the choice of the isotope (Table 1, Column 9);
no abundance value is stored. A tie between the two most abundant isotopes
is an error at import time; there is no fallback to Column 6. **No value is
written into the repository by this design**; the import is a later
contribution. File layout, key names and procedure details below are
(proposed).

- **Location.** `modules/system/data/isotopes/most-abundant-isotopes.json`
  with a provenance record `most-abundant-isotopes.provenance.json` beside
  it, installed and found at run time like the
  [basis-set data directory](basis.md#data-directory), under
  `<datadir>/mahoqc/isotopes/`.
- **Data file.** A MahoQC JSON document with `format`
  (`{"name":"mahoqc-isotope-masses","version":1}`), `mass_unit`
  (`"micro_unified_atomic_mass_unit"`, as published) and `elements`, an
  array ordered by atomic number of objects with exactly `atomic_number`,
  `symbol`, `mass_number` and `atomic_mass` (decimal text exactly as
  printed, without digit-group spaces), and `attribution`, a text naming
  AME2020, Wang et al. (2021) with its DOI, the CC BY 3.0 licence, and
  stating that the selection of nuclides and the format are MahoQC's (owner
  D5). No uncertainty, abundance or other value is stored. Elements without
  a Column 9 entry are absent.
- **Provenance record.** References with DOI, the AME table (I or A) and
  page of each mass, the Meija et al. Column 9 page used for each choice
  (page only, no abundance value), transcription date, the person or tool
  that transcribed and the person who checked independently, every
  correction with its source, the SHA-256 of the data file, the CC BY 3.0
  attribution of AME2020 and the licence statement of Meija et al. The rules of
  [published parameter sets](../../SOURCE_INDEPENDENCE.md#published-parameter-sets)
  are applied by analogy: values as published, units as published, no
  values from another program, independent second transcription.
- **Import procedure.** (1) For each element with a Column 9 entry, choose
  the isotope with the largest representative abundance. If the two largest
  are equal, or are given as intervals that overlap so that the larger is
  not determined, the import stops with an error naming the element and
  writes no file (owner D4); resolving such an element needs a new owner
  decision. (2) Read the atomic mass of that nuclide from Table I in micro-u, or from
  Table A when it lists the nuclide with more digits; reject values marked
  `#`. (3) A second person repeats steps 1–2 without seeing the first file;
  the two files must be identical. (4) A checker script compares the file
  against its provenance digest and checks ordering, uniqueness, the key
  grammar and that every mass number is consistent with the symbol.
- **Loading.** The reader converts micro-u to u by exact decimal scaling and
  then to electron masses with the existing factor "unified atomic mass unit
  to electron mass" of [`units-and-constants.md`](units-and-constants.md#derived-conversion-factors),
  in the working type. The data file is recorded in `provenance.data_files`
  with `kind` `isotope_masses`.
- **Masses of neutral atoms (owner D4).** AME tabulates the mass of the
  neutral atom; it is used as is, consistent with nuclei that carry their
  electrons in the Born–Oppenheimer picture. Nuclear masses are not
  formed.

<a id="symmetry-interaction-proposed"></a>
## Symmetry interaction (proposed)

Owner Q9 asked for a proposal; the default is kept simple.

- **Gradient.** The SCF runs with the input's [M4 symmetry policy](symmetry.md#input-and-catalogue-discovery)
  (enabled by default, geometry projected). The gradient itself is computed
  from AO quantities in the full basis, without symmetry blocking or
  symmetrization. With symmetry enabled, the covariance
  [`GRD-EQ-007`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-007)
  is checked: the defect
  $\delta_{\mathrm{sym}}=\max_{g,A}\lVert\mathbf g_{\pi_g(A)}-Q_g\mathbf g_A\rVert_{\infty}$
  over the operations (generators for continuous groups) of the working
  group is reported. A defect above the gate $\tau_{\mathrm{sym}}$ of the
  [threshold table](#thresholds) is `numerical_failure`, because invariant
  densities at a projected geometry imply covariance up to rounding, and a
  defect of the size of the force threshold would be a real error. With symmetry disabled the defect with
  respect to the detected group is reported when detection succeeds, and no
  failure or warning follows: a broken-symmetry branch is legitimate.
- **Optimization.** With symmetry enabled the working group and its action
  at the projected starting geometry are kept for the whole run and passed
  to `optimization` as the [symmetry constraint](#symmetry-constraint). Each
  gradient is reported raw and projected with $\Pi_{\mathrm{sym}}$; steps lie
  in the symmetric subspace, and each new geometry is re-projected at fixed
  action ([`SYM-EQ-002`](../formulation/symmetry/point-groups.md#sym-eq-002)).
  The SCF at every geometry uses that fixed working group (and any descent
  of the first evaluation is carried forward). A symmetry-breaking step
  therefore cannot occur. If detection at a later geometry finds a strictly
  larger group, a warning names it; the run does not switch groups. The
  output warns that a symmetric result is a stationary point whose minimum
  character must be checked by frequencies. To search for a broken-symmetry
  structure the user disables symmetry or requests a subgroup.
- **Frequencies.** The reference evaluation uses the input policy. Displaced
  evaluations run with symmetry disabled, since a Cartesian displacement
  breaks the group; a displaced run that leaves the reference branch is
  caught by the [branch checks](#branch-consistency) and is
  `numerical_failure`. The Hessian defect
  $\max_g\lVert T_g\mathsf HT_g^{T}-\mathsf H\rVert_{\max}$ over the working
  group is reported. Species labels of the normal modes are **deferred**:
  they need the M4 species of the displacement representation and a rule
  for degenerate modes, which can be added without changing the numbers.
  Using symmetry to reduce the number of displacements is deferred as well.

<a id="executables"></a>
## The executables

All three read `mahoqc-input` version 2 and write `mahoqc-output` version 3
(proposed: no version change). The new top-level input sections
`optimization` and `frequencies` are additions that do not change how any
document valid before is read; by the rule of
[schema identification](input-output-schema.md#schema-identification) this
needs no new version. The common reader learns the two section names; only
the executable that owns a section accepts it. Each executable echoes the
validated, defaulted input and writes JSON only on standard output.

<a id="input-documents"></a>
### Input documents

`system`, `basis`, `method`, `symmetry`, `numerics` and `output` are as for
[`mahoqc-scf`](scf.md#input-document), including `method.guess` for the first
evaluation. `numerics.thresholds` accepts the SCF keys, `symmetry_distance`,
and the M5 keys of each executable:

| Executable | Additional threshold keys | Additional section |
| --- | --- | --- |
| `mahoqc-scf-gradient` | none | none |
| `mahoqc-optimize` | `max_force`, `rms_force`, `max_displacement`, `rms_displacement` | `optimization` (optional) |
| `mahoqc-frequencies` | `finite_difference_step` | `frequencies` (optional) |

`optimization` members, all optional: `max_iterations` (integer at least 1,
default 100), `initial_trust_radius` and `max_trust_radius` (length
quantities, defaults 0.3 and 1 bohr, with $\Delta_0\le\Delta_{\max}$),
`initial_hessian_scale` (quantity in `hartree_per_bohr_squared`, default
0.5). `frequencies` member, optional: `masses`, an array of
`{"atom": <zero-based index>, "mass": {"value": …, "unit": "unified_atomic_mass_unit"}}`
objects, unique atoms, positive finite masses; atoms not listed use the data
table.

```json
{
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"geometry": {"file": "water.xyz"}, "charge": 0, "multiplicity": 1},
  "basis": {"name": "sto-3g"},
  "method": {"name": "rhf"},
  "optimization": {"max_iterations": 50},
  "numerics": {"scalar_type": "binary64", "thresholds": {"max_force": "1e-6"}}
}
```

Each user force threshold must be at least the orbital-gradient threshold in
effect, otherwise `invalid_input` at that key: a force test below the
gradient noise cannot be resolved ([scalar rules](scalar-types.md#thresholds-and-tolerances)).
`finite_difference_step` must be at most 0.1 bohr (proposed upper bound to
keep the displacement harmonic) and at least $16\sqrt e$ bohr.

<a id="output-documents"></a>
### Output documents

Common version-3 envelopes and provenance. The top-level `thresholds` record
holds every threshold in effect, including the derived gates
`gradient_symmetry` (hartree per bohr, null when not applicable) and, for
the optimizer and `mahoqc-frequencies` (branch checks), `energy_resolution`.

`mahoqc-scf-gradient` `results`: the members of the
[M3 output](scf.md#output-document-proposed-field-choices) in their order,
followed by

| Member | Value |
| --- | --- |
| `geometry` | Inline M1 geometry in bohr actually used (projected when symmetry is enabled) |
| `gradient` | Quantity `[3, atom_count]` in `hartree_per_bohr`, direction fastest |
| `gradient_terms` | Object with `nuclear_repulsion`, `one_electron`, `two_electron`, `overlap`, `truncation`, each like `gradient` |
| `gradient_diagnostics` | `net_force` `[3]`, `net_torque` `[3]` (hartree), `term_scale` scalar, `symmetry_defect` scalar or null, `dropped_overlap_modes` integer |
| `energy_weighted_density` | AO side-car `[ao_count, ao_count]` in hartree, quantity name `density_energy_weighted` |

`mahoqc-optimize` `results`:

| Member | Value |
| --- | --- |
| `iterations` | Inline rows: `iteration`, `energy`, `energy_change` (null first), `max_force`, `rms_force`, `max_displacement`, `rms_displacement`, `trust_radius`, `ratio` (null when not computed), `accepted` (Boolean), `hessian_update` (`"bfgs"`, `"skipped"` or `"none"`), `scf_iterations`, `symmetry_defect` (null off), `branch_overlap` (smallest singular value, null first) |
| `final_geometry` | Inline M1 geometry in bohr of the last accepted point |
| `final_energy`, `final_gradient` | As in `mahoqc-scf-gradient` (`energy` object and `gradient`) |
| `symmetry` | M4 record of the first evaluation plus `kept_group` and `larger_group_detected` (null or name) |
| `final_scf` | The M3 `results` members at the final geometry, with side-cars named as in M3 |
| `trajectory` | Side-car `[3, atom_count, accepted_count]` in bohr, quantity name `trajectory` |

`mahoqc-frequencies` `results`:

| Member | Value |
| --- | --- |
| `reference` | `geometry`, `energy`, `gradient`, `symmetry` of the reference evaluation |
| `masses` | Per atom: `atom`, `mass` (electron masses), `mass_input` (as given or as tabulated, in u), `source` (`"input"` or `"table"`), `mass_number` (null for input) |
| `hessian` | Side-car `[3*atom_count, 3*atom_count]` in `hartree_per_bohr_squared`, quantity name `hessian` (symmetric part) |
| `hessian_asymmetry` | Scalar $a_{\mathsf H}$ in `hartree_per_bohr_squared` |
| `external_modes` | `count`, `residual_coupling`, `residual_curvature` |
| `harmonic_energies` | Quantity `[n_vib]` in hartree, signed |
| `wavenumbers` | Quantity `[n_vib]` in `reciprocal_centimeter`, signed (additional unit, never a replacement) |
| `imaginary_count` | Integer |
| `normal_modes` | Side-car `[3*atom_count, n_vib]`, `dimensionless`, mass-weighted orthonormal columns |
| `displacements` | `count`, `total_scf_iterations`, `min_branch_overlap`, `max_slope_ratio`, `max_curvature_ratio` |
| `symmetry_defect` | Hessian defect or null |

New unit names (proposed, added to the [unit table](units-and-constants.md#unit-names)
when first written): `hartree_per_bohr`, `hartree_per_bohr_squared`,
`electron_mass`, `unified_atomic_mass_unit`, `reciprocal_centimeter`.
Mixed quantities in `net_torque` use `hartree`.

<a id="restart"></a>
### Restart (proposed)

M3 restart is accepted for the first evaluation only. Restarting an
optimization from its BFGS state, or reading a stored Hessian as the
initial matrix, is deferred; the final geometry of an optimization can be
used as the geometry of a new run. A frequencies run has no restart.

<a id="validation-and-errors"></a>
### Validation order and errors

After the M3/M4 stages (system, method, basis, symmetry controls, overlap,
restart):

| Condition | Error kind and location |
| --- | --- |
| Unknown or malformed M5 option, threshold below its floor, $\Delta_0>\Delta_{\max}$ | `invalid_input` at the offending key |
| Repeated or out-of-range atom in `frequencies.masses`; nonpositive mass | `invalid_input` at `frequencies.masses[i].atom` or `.mass` |
| Element without a tabulated mass and no input mass, including every element while no isotope table is installed (before the import) | `invalid_input` at `frequencies.masses`, naming the atom and element; raised during validation, before any SCF |
| Installed isotope data file unreadable or failing its digest (read only if some atom has no input mass) | `io_failure` or `invalid_input` at `frequencies.masses`, as for basis data |
| SCF nonconvergence at any geometry | `not_converged`, null location, message with evaluation index and displacement or iteration |
| Retained or dropped overlap count changes between geometries; retained/dropped gap unresolved | `numerical_failure`, null location |
| Gradient symmetry defect above the gate (symmetry enabled) | `numerical_failure`, null location |
| Branch check of a displaced evaluation failed in `mahoqc-frequencies` (overlap, slope or curvature) | `numerical_failure`, null location, message with the coordinate, the sign of the displacement and the failed check |
| Nonfinite energy, gradient, Hessian or model quantity; nonpositive reduced $\mathsf B$; trust radius collapse | `numerical_failure`, null location |
| Optimization cap exhausted | `not_converged`, null location, last four measures in the message |
| Two nuclei coincide after a step | `numerical_failure` (the step, not the input, produced it) |

No partial results or success side-cars accompany an error, following the
common rule. Owner (D6, 2026-12-13): this holds for `not_converged` from
`mahoqc-optimize` as well; the error document carries no last geometry or
trajectory (the message states the last four measures, as above).

<a id="thresholds"></a>
## Thresholds and finite-difference step

Let $p$ be the precision in bits and $e=2^{1-p}$ the spacing at one, as in
[M3](scf.md#thresholds); powers are evaluated as in M3. All values are
defaults that the input may override within the stated floors.

| Key | Meaning | Default |
| --- | --- | --- |
| `max_force` | $\tau_{F,\max}$, hartree per bohr | $16e^{1/2}$ |
| `rms_force` | $\tau_{F,\mathrm{rms}}$, hartree per bohr | $8e^{1/2}$ |
| `max_displacement` | $\tau_{D,\max}$, bohr | $64e^{1/2}$ |
| `rms_displacement` | $\tau_{D,\mathrm{rms}}$, bohr | $32e^{1/2}$ |
| `finite_difference_step` | $h$, bohr | $2e^{1/4}$ |
| `gradient_symmetry` (derived, reported) | $\tau_{\mathrm{sym}}$, symmetry and sum-rule gate, hartree per bohr | $\min\big(256e\max(1,g_{\mathrm{scale}}),\ \tau_{F,\max}/4\big)$ |
| `energy_resolution` (derived, reported) | $\varepsilon_E$, hartree | $16e\max(1,\lvert E\rvert)$ (provisional) |

| Type ($p$) | max force | RMS force | max displacement | RMS displacement | FD step $h$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| binary32 (24) | 5.52e-3 | 2.76e-3 | 2.21e-2 | 1.10e-2 | 3.72e-2 |
| binary64 (53) | 2.38e-7 | 1.19e-7 | 9.54e-7 | 4.77e-7 | 2.44e-4 |
| binary128 (113) | 2.22e-16 | 1.11e-16 | 8.88e-16 | 4.44e-16 | 7.45e-9 |
| MPFR (256) | 6.65e-38 | 3.32e-38 | 2.66e-37 | 1.33e-37 | 1.29e-19 |
| MPFR (512) | 1.95e-76 | 9.77e-77 | 7.82e-76 | 3.91e-76 | 6.99e-39 |

**Reasoning (heuristic, to be calibrated).** The M3 orbital-gradient
threshold $8e^{3/4}$ sets the gradient noise. The force thresholds are a
factor $2e^{-1/4}$ above it (more than 100 for binary32), so the force test
is resolvable; at $\tau_{F,\max}$ and curvatures of order one the remaining
displacement is of order $e^{1/2}$ bohr and the energy excess of order $e$
times a modest factor, matching the precision of the M3 energy. The
displacement thresholds are four times the force thresholds in bohr. Because
the predicted step uses $\mathsf B$, not the true Hessian, this makes the
displacement test binding for curvatures of $\mathsf B$ below about a quarter
of a hartree per bohr squared; a soft direction that has not yet been
sampled keeps the curvature $k_0=1/2$ of $\mathsf B_0$ and is not guarded by
the displacement test (a review run on a quadratic with curvature
$10^{-3}$ stopped 0.47 bohr from the minimum in binary32). The frequency run
is the check of a converged geometry. Requiring at least one BFGS update
along each search direction before convergence is an option to be decided
in part C on the soft-mode synthetic test; it is not part of the default.
The symmetry and sum-rule gate $\tau_{\mathrm{sym}}$ is a rounding-level
multiple of $e$ times the term scale, because the defect of a symmetric
determinant and the translational sums are rounding errors of the
contraction; it is capped at a quarter of the type's default $\tau_{F,\max}$
so that a defect of the size of the convergence threshold can never pass.
The factor 256 is calibrated in part B. The finite-difference
step balances truncation $h^{2}$ against noise $8e^{3/4}/h$
([`FRQ-EQ-106`](../derivations/gradients/harmonic-frequencies.md#frq-eq-106));
$h=2e^{1/4}$ is that balance for third derivatives of order one, giving a
Hessian error of order $e^{1/2}$. None of these are bounds; part C and part
D calibrate them on the regression set, and the binary32 behaviour is
measured, not assumed (owner). For binary32 a review measurement (binary32
SCF densities, derivative integrals in binary64, so indicative only) found
the default $h=3.72\times10^{-2}$ truncation dominated (Hessian error
$5.8\times10^{-4}$ against $8.6\times10^{-5}$ at $h=10^{-2}$); the rule is
not changed now, and part D measures $h\in\{10^{-2},2\times10^{-2},3.72\times10^{-2}\}$
bohr in binary32 so that the owner sees the trade-off
([verification plan](../verification/gradients.md#precision-per-type)).

<a id="determinism"></a>
## Determinism and reproducibility

Serial MahoQC loops in fixed orders: shell quartets in M2 canonical order,
coordinates atom-major with direction fastest, displacements as in part D,
terms summed in the fixed order of [part B](#gradient). The
[runtime reproducibility limits](runtime-model.md#reproducibility) and
[SCF branch limits](scf.md#reproducibility-and-deferred-work) apply:
eigenvector signs and degenerate rotations from the back end are reported as
returned. Normal-mode vectors of degenerate frequencies, and the
optimization trajectory, are not compared bitwise across back ends; final
geometries, energies, gradients and frequencies are compared with tolerances.

<a id="cost"></a>
## Cost

One gradient costs about one SCF plus a pass over the derivative ERIs
(twelve derivative components per quartet). An optimization costs one
gradient per evaluated point. A frequency run costs $6N_{\mathrm{nuc}}+1$
gradients; for MPFR this limits the regression set to small molecules.

<a id="deferred"></a>
## Deferred

Owner: transition states, constraints, IR intensities, thermochemistry,
analytic Hessian, internal coordinates. Proposed additionally deferred:
use of translational invariance or point-group symmetry to save derivative
integrals or displacements; optimizer restart and an initial Hessian from a
frequencies run; normal-mode species labels; isotopologue input beyond
per-atom masses; parallel evaluation of displacements; screening.

<a id="owner-decisions-and-proposals"></a>
## Owner decisions and proposals

Owner decisions of 2026-12-11 (Q1–Q9) are listed in the
[notes](../notes/gradients/m5-gradients-notes.md#scope).

<a id="owner-decisions-of-2026-12-13"></a>
### Owner decisions of 2026-12-13

Binding; they replace the corresponding proposals of the earlier draft.

- **D1 (derivative kernels).** The derivative-integral kernels are in the
  public interface of `integrals` ([part A](#derivative-integrals)).
- **D2 (`optimization` and `frequencies`).** Geometry optimization and
  harmonic analysis live in two method-independent modules of layer 2:
  `optimization` (Cartesian trust-region BFGS, used by `mahoqc-optimize`)
  and `frequencies` (finite-difference Hessian of gradients, mass
  weighting, projection and harmonic analysis, used by
  `mahoqc-frequencies`). They do not depend on each other; each depends
  only on `core`, `linalg` and `system`. The rigid-motion (translation and
  rotation) vectors used by both live in `system`. Each module defines its
  own provider interface for what it needs (energy and gradient for
  `optimization`, gradient for `frequencies`); `scf_gradient` supplies the
  adapters. Both are reusable by later gradient milestones
  ([modules](#modules), [provider](#provider),
  [rigid-motion vectors](#rigid-motion-vectors),
  [architecture](architecture.md#modules)). This form of D2, also of
  2026-12-13, replaces the single combined module recorded earlier that
  day.
  Judge decisions J1 and J2 of 2026-12-13 ([below](#judge-decisions-of-2026-12-13))
  refine the provider of `frequencies` and the content of `system`.
- **D3 (truncated retained spaces).** Gradients are supported for truncated
  retained spaces through
  [`GRD-EQ-004`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-004);
  the failures for a change of the retained rank and for an unresolved
  retained/dropped gap are kept.
- **D4 (masses).** Masses of the neutral atom of the most abundant isotope;
  a tie between the two most abundant isotopes is an error at import time,
  with no fallback to Column 6 ([isotope data](#isotope-mass-data)).
- **D5 (isotope data).** Only the mass number of the most abundant isotope
  of each element and its AME2020 mass are stored (CC BY 3.0, with
  attribution); Meija et al. (2016) (CC BY-NC-ND 4.0) is cited as the basis
  of the choice and no abundance value is stored. No value is added to the
  repository by these documents.
- **D6 (`not_converged`).** An optimization that exhausts its cap follows
  the common error rule: no partial results
  ([errors](#validation-and-errors)).
- **D7 (constructed masses).** Constructed integer masses given as input
  overrides are allowed in regression cases; cases with physical masses are
  added after the import ([verification](../verification/gradients.md#regression-plan)).
- **D8 (PySCF limits).** Gradient components $10^{-8}$ hartree per bohr,
  Hessian entries $10^{-7}$ hartree per bohr squared, wavenumbers
  $10^{-2}$ cm⁻¹ above 100 cm⁻¹
  ([black-box plan](../verification/gradients.md#black-box-comparison-plan)).

<a id="judge-decisions-of-2026-12-13"></a>
### Judge decisions of 2026-12-13

Engineering choices within the owner decisions, binding.

- **J1 (`frequencies` provider).** The `frequencies` provider returns the
  gradient and the energy of the same evaluation, both required. The
  slope and curvature branch checks always run; there is no path that
  skips them or reports them as not applicable. The overlap check runs
  whenever the provider supplies `continuity`, which the Hartree–Fock
  provider always does ([provider](#provider),
  [branch checks](#branch-consistency)).
- **J2 (orthonormal rigid-motion vectors).** The orthonormalization of
  the rigid-motion vectors is in `system`, one implementation with one
  documented cutoff; `optimization` and `frequencies` call it with their
  weights and origin. `system` keeps its dependencies (`core`, `io`) and
  does not depend on `linalg`: the rigid-motion vectors and the nuclear
  repulsion gradient use plain arrays, and the orthonormalization is
  modified Gram–Schmidt applied twice, the cutoff deciding the rank 6, 5
  or 3, with no eigendecomposition. Span and rank agree with the earlier
  eigendecomposition description
  ([rigid-motion vectors](#rigid-motion-vectors)).

<a id="proposals-for-review"></a>
### Proposals for review

1. A public spin-Fock builder in `scf`; nuclear repulsion gradient and
   isotope reader in `system`; kernel names and block layout in
   `integrals`.
2. Provider interface members of `optimization` and `frequencies`, the
   symmetry data passed to each as linear algebra, the signatures of the
   rigid-motion vectors and their orthonormalization in `system`,
   the typed APIs of both modules, and the Hartree–Fock adapters in
   `scf_gradient`.
3. The retained/dropped gap gate $64e\max(1,s_{\max})$.
4. Energy-weighted density for ROHF from the two physical spin Focks,
   $\Omega=\sum_{\sigma}P^{\sigma}F^{\sigma}P^{\sigma}$ (a consequence of the
   derivation, recorded here because it differs from using $F_{\mathrm R}$).
5. Default thresholds, finite-difference step and floors in the
   [table](#thresholds); no tighter SCF default for gradients.
6. Initial matrix $k_0=1/2$; trust-region constants $\Delta_0=0.3$,
   $\Delta_{\max}=1$ bohr, quarter-step shrink, doubling at $\rho>3/4$ on
   the boundary, rejection when the energy does not decrease, energy
   resolution with the provisional prefactor $c_E=16$ and gradient-based
   acceptance when the energy change is unresolved, collapse failure; BFGS skip margin $\sqrt e$; update on
   rejected points; convergence on the predicted next step; cap 100.
7. Carried-orbital guess with Löwdin re-orthonormalization from the
   evaluation named by `start`, and the branch diagnostic: a warning in the
   optimizer, `numerical_failure` with the slope and curvature checks in the
   Hessian driver.
8. Displaced evaluations without symmetry, in fixed order, from the
   reference orbitals; no use of redundancy.
9. Symmetry policy of [the section above](#symmetry-interaction-proposed),
   including the failure gate $\tau_{\mathrm{sym}}$ and the deferral of mode
   labels.
10. Input sections, threshold keys, output members, unit names and schema
    versions unchanged at input 2 and output 3.
11. Isotope data file layout and key names, location, import and checking
    procedure, attribution text; per-atom mass override in the input.
12. Error mapping of [the table above](#validation-and-errors).
