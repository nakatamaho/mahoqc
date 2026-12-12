# M4 working notes: molecular symmetry

Non-normative, 2026-12-12. The [roadmap](../../../ROADMAP.md) and owner
require A detection and geometry symmetrization, B computed characters,
matrices and projected AOs, C real RHF/UHF/ROHF using the full group by
default, D regressions, samples and black-box comparison. Always report
detection. Include finite axial families without an order cutoff, cubic and
icosahedral groups, direct continuous linear and atomic blocks,
and real pairs of conjugate species. Use all M3 real precisions. No code or
acceptance evidence in this contribution.

## Sources consulted

- [MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest):
  followed the index on symmetry constraints to p. 90 (Sec. 3.3.1,
  restrictions on variations), pp. 135–136 (Sec. 4.4, discussion and
  Eqs. (4.4.1)–(4.4.7), closure before inferring commutation in a subspace),
  p. 435 (discussion following Eq. (10.1.9), Abelian case), p. 497
  (Eqs. (10.10.1)–(10.10.4), contrasting restrictions), and p. 499
  (spatial instabilities). Spatially constrained UHF is an additional
  restriction here. These passages do not prescribe our non-Abelian solver.
- [Loos](../../references/bibliography.md#loos-2026), Table 1, p. iv:
  checked orbital, spin and nuclear labels against [notation](../../formulation/notation.md).
  Use the repository's separate fourth AO and spin indices.
- **Initial draft (before the papers arrived), source fidelity pending:** Beruski and Vidal, Dixon, Dupuis and King are
  candidates for later review, not consulted or used. No claim of following
  any of their algorithms. Derive from isometry, finite group algebra and
  the [M2 basis](../../formulation/basis/gaussian-basis.md) and [M3 equations](../../formulation/scf/hartree-fock.md).
  No tabulated characters or external program logic.

## Follow-up after review (2026-12-12)

The three papers and Serre are now available. Printed pages and external
numbers below identify the comparisons made after the initial derivation.

- [Beruski and Vidal](../../references/bibliography.md#beruski-vidal-2014),
  pp. 291–294 (Fig. 3, p. 293): mass center, rotor classification and
  inertia of isotope-compatible sets suggest operations to test globally;
  inversion distinguishes the linear cases. On pp. 294–295 the unnumbered
  distance averages, objective and derivative concern tolerance selection
  for fewest sets and constrained coordinate recovery. Our equal-weight
  centroid, charge test and fixed-action projection answer a different
  question. The ammonia precision on p. 296 concerns inertia, not our lengths.
- [Dixon](../../references/bibliography.md#dixon-1967), pp. 446–447 (1)–(2):
  Burnside class products suggest a smaller character problem. Divide the
  central scalar by class size. We need neither the prime-field computation
  (3)–(5) nor reconstruction from powers (6)–(9), pp. 447–449. Matrices
  still need a separate construction.
- [Serre](../../references/bibliography.md#serre-1977), §§2.2–2.7, pp. 13–24:
  averaging, orthogonality, completeness and the difference between selecting
  an entire species and transferring one row. Ch. 4, pp. 32–34 covers compact
  groups. §13.2, pp. 106–109 distinguishes real matrices from real traces.
  Use the indicator before extracting a real copy. Neither numerical gaps
  nor molecular group classification are taken from these results.
- [Dupuis and King](../../references/bibliography.md#dupuis-king-1977),
  pp. 615–616 (2)–(3), (5)–(11): nonorthogonal coefficient actions, density
  versus Fock. Compare pp. 618–619 (23), (26)–(31), p. 620 (41)–(45) and
  p. 621 (51)–(57) with our full contractions, not a reduced integral list.
  Use occupied spaces rather than inferring a matrix from its diagonal density.

Owner clarification: try the detected group first. A partial aufbau shell
(including OH pi or atomic p) requires reported descent to the largest
available subgroup of D2h type; explicit split counts are errors. Permit a
requested subgroup. Detection failure must not prevent a disabled calculation.

## Review follow-up: geometry fits

For a thin cloud a cross covariance may lose the sign of the last direction.
Use both polar witnesses and a separate rank approximation to exclude maps.
For requests look first for a single free axis or a planar orbit: split sums
and differences for an involution and use the trace argument on the two
opposite differences for a square. Check symmetry on the returned array,
not on the projection a second detection would make.

Round 2: squaring the involution fit hides small but resolved residuals.
Keep cross and dot products as linear rows. Test exact containment before
fitting. For a rigid single orbit the stabilizer fixes the seed up to scale;
allow either parity in the trace argument. A fixed point off the centroid
of a cyclic square can couple height and normal and needs separate care.

Round 3: detection defines the resolved geometry even for a contained
request. In a forced fit, inspect the entire kernel, not just generators.
Relax the shared frame across orbits: if individual template optima fit
in one frame, no coupled iteration can improve the cost.

Round 4: a singular gap measures direction uncertainty, not equality of
projection costs. Compare the actual residuals. For a bent triple the
swapped difference and the bend already identify both mirror planes;
check that action before iterating on the poorly conditioned bend.

## Draft checks and open questions

Hand checks, not machine verification: a triangle has two orthogonal lifts
per in-plane permutation; averaging with the plane reflection removes the
normal displacement. For a quarter turn about z, the active x orbital goes
to y (third spherical p component). In a threefold cyclic action the two
nontrivial roots sum to minus one; their real trace has character norm
squared two, not one. With two copies a skew cross-coupling can commute with
every rotation. Equal independent real row solves are then **not** valid.
Similarly a normalized Cartesian d shell is not Euclidean orthogonal under
general rotations. Check retained-space closure, not just the metric.
A single electron in an isolated pi pair selects a direction; changing its
real phase cannot give an invariant rank-one projector.

Review counterexamples: compare two noisy distances via the projected
ones, paying for four endpoints. A thin polygon can still pass that screen
without matching in space. Test sites before closure. For a pair of p shells
on the C3v axis, the transverse planes mix by shell, not by row; the two
axial functions transform independently of the planes.

For owner review (proposed): detection target and override, calibrated gates,
axis and subgroup tie rules, generated labels, occupation ties, nonclosed
rank refusal, interfaces and versioned opt-out migration.
See [design](../../design/symmetry.md) for the proposals and
[verification](../../verification/symmetry.md) for outstanding calibration.
