# M5 working notes: gradients, geometry optimization and frequencies

Non-normative, 2026-12-13. The [roadmap](../../../ROADMAP.md) and the owner
decisions of 2026-12-11 (Q1–Q9) fix five parts: A nuclear derivatives of the
M2 integrals and of the nuclear repulsion; B analytic RHF, UHF and ROHF
gradients; C geometry optimization; D harmonic frequencies; E regression
cases, samples and a black-box comparison with PySCF through its documented
user interface. This contribution is documentation only: no code, tools,
tests or data. The owner decisions of 2026-12-13 (D1–D8) settled the open
questions listed [below](#open-questions). Everything not fixed by the owner
is marked **(proposed)** here and in the
[design](../../design/gradients.md#owner-decisions-and-proposals).

<a id="scope"></a>
## Scope

- **Owner decisions (binding).** Module `scf_gradient`; executables
  `mahoqc-scf-gradient`, `mahoqc-optimize`, `mahoqc-frequencies`.
  Derivative integrals by raising and lowering the angular momentum on the
  M2 McMurchie–Davidson route, checked by finite differences and an
  independent Python reference. Hessian by central differences of analytic
  gradients. Cartesian BFGS with a trust region; convergence on maximum and
  RMS force and displacement. Mass-weighted Hessian with translations and
  rotations projected out; masses of the most abundant isotope. All M3/M4
  scalar types; the binary32 budget is measured, not assumed.
- **Owner decisions of 2026-12-13 (binding).** D1–D8, listed in the
  [design](../../design/gradients.md#owner-decisions-of-2026-12-13): kernels
  public in `integrals`; optimizer and harmonic analysis in two
  method-independent layer-2 modules, `optimization` and `frequencies`,
  independent of each other (dependencies `core`, `linalg`, `system`), each
  with its own provider interface (energy and gradient; gradient) for which
  `scf_gradient` supplies adapters, and the rigid-motion vectors in
  `system`; truncated retained spaces supported; neutral-atom masses
  of the most abundant isotope with a tie as an import error; only mass
  numbers and AME2020 masses stored; no partial results on `not_converged`;
  constructed integer masses allowed in regression cases; PySCF limits.
- **Judge decisions of 2026-12-13 (binding).** J1 and J2, listed in the
  [design](../../design/gradients.md#judge-decisions-of-2026-12-13): the
  `frequencies` provider returns energy and gradient, both required, and
  the slope and curvature checks always run (the overlap check whenever
  the provider supplies `continuity`, always for HF); the
  orthonormalization of the rigid-motion vectors is in `system`, by
  modified Gram–Schmidt applied twice on plain arrays, so that `system`
  does not depend on `linalg`.
- **Out of scope (owner).** Transition states, constraints, IR intensities,
  thermochemistry, analytic Hessian (coupled-perturbed Hartree–Fock),
  internal coordinates.
- **Symmetry (owner asked for a proposal).** See the
  [design](../../design/gradients.md#symmetry-interaction-proposed). Short
  form: gradients are computed in the full AO basis without symmetry blocking
  and checked for covariance; the optimizer keeps the starting working group
  and cannot take a symmetry-breaking step; displaced geometries of the
  finite-difference Hessian run without symmetry; species labels of the
  normal modes are deferred.

<a id="sources-consulted"></a>
## Sources consulted

Page numbers are printed page numbers. Equation numbers in parentheses are
the source's own numbering, not MahoQC IDs.

- [MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest),
  Sec. 4.2.6, pp. 119–120, Eqs. (4.2.51)–(4.2.54): Hellmann–Feynman theorem
  and its failure for a variational space that moves with the nuclei. Sec.
  4.2.7, p. 123, the paragraph following Eq. (4.2.73) (the equations
  themselves are the virial scaling-force relations): translational and
  rotational conditions on the Cartesian forces. Sec.
  9.2.2, p. 340, Eq. (9.2.5): derivative of a Cartesian Gaussian with
  respect to its center as raising and lowering of the power. Sec. 9.3.1,
  p. 345, Eq. (9.3.4), and Sec. 9.3.2, p. 346, Eq. (9.3.14): translational
  invariance of two- and three-center integrals. Sec. 9.4.2, p. 350,
  Eq. (9.4.5): differentiation of Hermite Gaussians. Sec. 9.9.1, pp.
  373–374, Eqs. (9.9.1), (9.9.5), (9.9.7), (9.9.9) and (9.9.10) (p. 374):
  Coulomb integrals differentiated with respect to the operator center as
  higher Hermite indices; Eq. (9.9.10) is the direct comparison for the
  sign of the operator-center derivative. These were used to compare our own derivations, not copied.
- [Pulay (1969)](../../references/bibliography.md#pulay-1969), pp. 197–202:
  the force method; Eq. (2) on p. 199 splits the force into the
  Hellmann–Feynman and wave-function terms; Eq. (3), p. 199, the
  closed-shell energy with an unscaled density $D=CC^{T}$ (no factor two,
  unlike [`NOT-EQ-017`](../../formulation/notation.md#not-eq-017)); Eqs.
  (4)–(6), p. 200, the idempotency condition, its derivative and the
  particular solution $\partial D/\partial q=-D(\partial S/\partial q)D$;
  Eq. (7), p. 200, the resulting wave-function force; Sec. 4, pp. 201–202,
  Cartesian versus internal forces; Sec. 5, p. 202, relaxation of the
  geometry with a guessed force-constant matrix, restricted to totally
  symmetric coordinates; footnote on p. 202, mass-weighted generalized
  inverses. Pulay's force constants are obtained by differentiating
  analytic forces numerically (pp. 197–198), the route of owner decision 4.
- [Schlegel (1982)](../../references/bibliography.md#schlegel-1982), pp.
  214–218: Hessian (not inverse) updating, line search by a constrained
  quartic, eigenvalue sign reversal and step scaling (p. 216), and the
  four-part convergence test on RMS and largest gradient and estimated
  displacement (p. 216). We adopt the four-part test (owner decision 5)
  but neither the update of Eq. (4), p. 215, nor the line search, nor any
  threshold value; the paper gives no numerical thresholds.
- [Fletcher (1970)](../../references/bibliography.md#fletcher-1970), pp.
  317–320: Eq. (1) the inverse update, Eqs. (4)–(6) the dual pair, of which
  Eq. (6), p. 319, is the direct update of the Hessian approximation used
  here; p. 318 the requirement $\delta^{T}\gamma>0$ for positive
  definiteness and the replacement of the exact line search by a sufficient
  decrease test. Fletcher's symbols $\delta$, $\gamma$, $\Gamma$ correspond
  to our $\mathsf s$, $\mathsf y$, $\mathsf B$. The trust region is not
  taken from this paper.
- [Wang et al. (2021)](../../references/bibliography.md#wang-2021),
  p. 030003-5: explanation of Table I (atomic mass of the neutral atom in
  micro-u with one-standard-deviation uncertainty; `#` marks values not
  derived from purely experimental data) and p. 030003-2 for Table A, which
  gives additional digits for the most precisely known light nuclides.
  Only the table layout was read to design the data format; no value was
  transcribed.
- [Meija et al. (2016)](../../references/bibliography.md#meija-2016),
  pp. 293–296, Sec. 4 and the column descriptions of Table 1: Column 9 holds
  the representative isotopic abundance (sometimes an interval), Column 6
  the best single measurement. Only the column definitions were read; no
  value was transcribed. The article states a CC BY-NC-ND 4.0 licence on
  p. 293 (settled by owner decision D5, see [open questions](#open-questions)). Wang et al. (2021) state
  on p. 030003-1 that their content may be used under the terms of the
  Creative Commons Attribution 3.0 licence.
- [Loos (2026)](../../references/bibliography.md#loos-2026), Table 1,
  pp. iv–v: orbital, density and nuclear symbols, checked against the
  [notation](../../formulation/notation.md); the text contains no gradient
  formulation that we use.

**Source fidelity pending.** The owner's brief listed the five
Crossref-verified sources as not yet available. Their PDFs were found in the
private reference directory on 2026-12-13 and were opened for the pages
listed above. The derivations below were written independently; a second
reader should still compare the cited equations, in particular Pulay (1969)
Eqs. (6)–(7) with [`GRD-EQ-003`](../../formulation/gradients/hartree-fock-gradients.md#grd-eq-003)
and Fletcher (1970) Eq. (6) with
[`OPT-EQ-005`](../../formulation/gradients/geometry-optimization.md#opt-eq-005),
before the source-fidelity layer of the
[verification plan](../../verification/gradients.md#source-fidelity) is
declared complete. No isotope mass or abundance value is written into the
repository by this contribution.

<a id="checks-while-drafting"></a>
## Checks made while drafting

Hand checks, not machine verification:

1. Differentiated $(x-R)^{a}\exp(-\xi(x-R)^{2})$ with respect to $R$ for
   $a=0,1,2$ and compared with $2\xi G_{a+1}-aG_{a-1}$.
2. For an s and a p primitive on two centers, the sum of the two center
   derivatives of the one-dimensional overlap vanishes term by term after
   using the Hermite recurrence; the same for the operator-center term of
   the nuclear attraction with $\partial/\partial X$ acting on
   $\mathcal R^{(0)}_{000}$.
3. RHF special case of the energy-weighted density: with $P^{\sigma}=P/2$
   and $F^{\sigma}=F$, $\sum_{\sigma}P^{\sigma}F^{\sigma}P^{\sigma}=\tfrac12PFP$,
   which for canonical orbitals is $2\sum_{i}\epsilon_{i}C_{\mu i}C_{\nu i}$
   and agrees with Pulay's Eq. (6) after his factor-two convention.
4. ROHF: checked that the difference between the symmetrized derivative
   matrix and $\sum_{\sigma}P^{\sigma}F^{\sigma}P^{\sigma}$ consists only of
   closed–open entries of $F^{\beta}$, closed–virtual entries of
   $F^{\alpha}+F^{\beta}$ and open–virtual entries of $F^{\alpha}$, which are
   exactly the blocks that vanish by
   [`ROH-EQ-101`](../../derivations/scf/hartree-fock.md#roh-eq-101).
5. Truncated retained space: for a two-function model with overlap $\sigma$
   between two s functions, the retained eigenvector is fixed by symmetry,
   so the subspace term vanishes; it is nonzero only when the overlap
   eigenvectors rotate with the geometry. This motivated the
   [truncated-space verification model](../../verification/gradients.md#oracles-b).
6. Rotation origin: moving the origin from $\mathbf o$ to $\mathbf o'$ adds
   to each rotation vector a combination of translations, so the span of
   translations and rotations, mass-weighted or not, is the same for every
   origin, and so are the projectors and the frequencies. The center of mass
   only makes the raw mass-weighted translation and rotation vectors
   mutually orthogonal; the centroid used by the optimizer (the M4 center)
   is an equally valid choice. Corrected after review: an earlier draft
   stated that the center of mass was required.
7. Units: with mass in electron masses and the Hessian in hartree per bohr
   squared, $\sqrt{\theta_k}$ is in units of $E_{\mathrm h}/\hbar$, so
   $\hbar\omega$ is in hartree and the existing CODATA factor from hartree
   to reciprocal centimeter converts it without a factor $2\pi$.

<a id="open-questions"></a>
## Open questions for the owner

All settled by the owner on 2026-12-13; the decisions are recorded in the
[design](../../design/gradients.md#owner-decisions-of-2026-12-13).

1. **Placement of the derivative-integral kernels.** Settled (D1): public
   interface of `integrals`.
2. **Placement of the optimizer and harmonic analysis.** Settled (D2): two
   method-independent modules in layer 2, `optimization` (Cartesian
   trust-region BFGS, used by `mahoqc-optimize`) and `frequencies`
   (finite-difference Hessian of gradients, mass weighting, projection and
   harmonic analysis, used by `mahoqc-frequencies`), which do not depend on
   each other and depend only on `core`, `linalg` and `system`; the
   rigid-motion vectors used by both live in `system`; each module defines
   its own provider interface (energy and gradient; gradient), with
   adapters supplied by `scf_gradient`; reusable by M10, M11, M16 and M18.
   This replaces the single combined module recorded earlier on
   2026-12-13. Judge decisions of 2026-12-13: the `frequencies` provider
   returns the energy as well, both required, so the slope and curvature
   checks always run (J1); the orthonormalization of the rigid-motion
   vectors is also in `system`, by modified Gram–Schmidt applied twice with
   one documented cutoff, without `linalg` (J2). The earlier proposal of a namespace inside
   `scf_gradient` was not adopted.
3. **Truncated retained spaces.** Settled (D3): supported through the
   subspace-rotation term; the failures for a rank change and an unresolved
   gap are kept.
4. **Masses.** Settled (D4): neutral-atom (AME) masses of the most abundant
   isotope; a tie between the two most abundant isotopes is an error at
   import time, without the Column 6 fallback of the earlier proposal.
5. **Isotope data rights.** Settled (D5): only the mass number of the most
   abundant isotope per element and its AME2020 mass are stored, under CC BY
   3.0 with attribution; Meija et al. (CC BY-NC-ND 4.0) are cited as the
   basis of the choice and no abundance value is stored. Values are still
   not added by this contribution.
6. **`not_converged` from `mahoqc-optimize`.** Settled (D6): the common
   error rule, no partial results.
7. **Constructed integer masses in regression cases.** Settled (D7):
   allowed as input overrides; cases with physical masses are added after
   the import.
8. **Black-box limits.** Settled (D8): gradient components $10^{-8}$
   hartree per bohr, Hessian entries $10^{-7}$ hartree per bohr squared,
   wavenumbers $10^{-2}$ cm⁻¹ above 100 cm⁻¹.
