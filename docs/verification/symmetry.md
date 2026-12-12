# Verification plan for `symmetry` and symmetry-constrained SCF

M4 A–D, **(proposed)**, not results. Require independent evidence at each
stage before freezing regressions. [Equations](../formulation/symmetry/point-groups.md),
[derivation](../derivations/symmetry/point-groups.md), [design](../design/symmetry.md).

## Source fidelity

Review the [notes and page record](../notes/symmetry/m4-symmetry-notes.md)
against the permitted material. Check the distinction between exact operator
commutation and closed finite spaces, and between spatial restrictions and
spin restrictions. The Abelian orbital argument alone does not establish
row transfer, realification or open-shell filling. Review those derivations
independently. Follow-up 2026-12-12: the initially missing papers and
Serre were consulted. For C compare [Dupuis and King](../references/bibliography.md#dupuis-king-1977)
pp. 615–616 (2)–(3), (5)–(11), pp. 618–619 (23), (26)–(31), p. 620
(41)–(45), p. 621 (51)–(57). Check the factor of two in the closed-shell
spin sum, opposite tensor transformations and full contraction, not a
weighted skeleton or an extension of their proof to open shells. No library
or printed character table is a reference fixture.

## Mathematical correctness

### A. Independent geometry and coverage

Contrast [Beruski and Vidal](../references/bibliography.md#beruski-vidal-2014)
pp. 291–294 (Fig. 3 p. 293), pp. 294–295 (unnumbered distance objective,
averages and derivative), p. 296 (inertia precision). Test the full cloud;
do not use their rotor classification, tolerance search or coordinate
optimization as an oracle for our projection.

Construct intended actions directly from rotations about z, transverse
half turns, mirrors, inversion and products. For the polyhedral cases use
exact signed vertex sets: sign triples of fixed product for tetrahedral
vertices, coordinate unit vectors with both signs for octahedral vertices,
and cyclic permutations of $(0,\pm1,\pm(1+\sqrt5)/2)$ for icosahedral
vertices. Enumerate maps between oriented vertex frames, including opposite
handedness, and check all vertices. Select proper operations by determinant;
add inversion to T separately from tetrahedral mirrors. Use orbits of several
generic seeds with distinct charges to suppress accidental extra operations.
For example a bare regular polygon tests `Dnh`, **not** `Cn`. Certify the
full stabilizer independently by mapping a spanning tuple to all equal-Gram
tuples and testing the induced isometry on the cloud. Include both lifts for
planar tuples. This oracle does not average permutation projectors.

Cover `C1`, `Cs`, `Ci`, `Cn`, `Cnv`, `Cnh`, `S2n`, `Dn`, `Dnh`, `Dnd`,
`T`, `Td`, `Th`, `O`, `Oh`, `I`, `Ih`, both linear groups and the atom.
Include small aliases (`S2` = `Ci`), odd and even n, prime and composite n,
`D2` axis ties, `S6` and at least one n above the largest polyhedral axis
order. For unbounded families prove generator relations symbolically for
integer n (a principal turn to power n gives identity; a transverse half
turn or vertical reflection conjugates it to its inverse; a horizontal
mirror commutes; an improper principal step squares to a proper turn) and run instance checks at n = 2, 3, 4, 5, 6, 7, 12, 31 where distinct (D31h has order 124).
Require the algebra checks below **for every computed group**, not just these
examples. Finite samples alone do not prove all orders.

Use exact SymPy arithmetic for small rational/algebraic actions and mpmath
for generic rotations. Check [`SYM-EQ-101`](../derivations/symmetry/point-groups.md#sym-eq-101)
and the lift product, including a planar mirror with identity permutation.
Solve the fixed-point constraints by independent nullspace projection;
compare the fitted-action result to [`SYM-EQ-002`](../formulation/symmetry/point-groups.md#sym-eq-002).
Check centroid, all site images, orthogonality of correction to the fixed
space, idempotence and maximum shift. For a line use analytical axial pairs
with and without an unlike end atom. Test charge substitution, translated,
reflected, arbitrarily rotated and reordered geometries; conjugate operations
and relabel sites before comparison. Do not compare lab-frame signs.

### A. Named counterexamples and calibration set

- **Rectangle → D4h.** Four identical sites at $(\pm(1+0.6t),\pm(1-0.6t),0)$,
  $t=0.001$ bohr. Exchanging edges changes distance by $2.4t$. Enumerate
  all 24 permutations: the old $2t$ filter leaves four site maps and a
  closed D2h; $4t$ retains eight. Require both planar lifts, the unit
  half-side square, maximum shift $0.6\sqrt2 t$ and worst image mismatch
  $1.2\sqrt2 t$. Redetection of a wrongly retained rectangle cannot fix it.
- **Lifted hexagon → Cs.** Unit-radius regular hexagon in bohr, one site
  raised $10t$, $t=10^{-5}$ bohr. Best-plane maximum miss is about $5t$.
  All twelve polygon maps pass the distance screen; averaging them before
  site tests gives eigenvalues $0,1/3,1/3,1/3,1,1$ (check the limiting
  values to fit accuracy). Verify with independent orthogonal fits that
  only identity and the mirror through the lifted and opposite sites pass.
  Reject the other candidates, not the cloud. Require Cs when resolved;
  distinguish arithmetic refusal at inadequate precision.
- **Translation.** Twelve sites, unit radius and input scale 6 bohr, e.g.
  the four sites $(\pm1,0,0)$ and $(0,\pm1,0)$ plus the eight points
  $(\pm1/2,\pm1/2,\pm1/2)$, all exactly representable, translated
  by five along x. Compare with centered data. At binary32 the proposed
  default requires $B/L<5.382$; expect refusal even for exact axial extrema.
  Repeat with a resolved override and higher precisions.
- **Rounded triangle.** Equilateral side 2 bohr, third vertex height
  1.73205081 in decimal. Compare exact high-precision input, rounded default
  (expect D3h at binary32 but C2v at binary64 and higher) and an override covering rounding
  (recover D3h). Do not treat decimal truncation as arithmetic error.
- **Thin clouds.** Sweep out-of-plane heights across t, rotate the cloud
  and vary tuple conditioning. Include resolved asymmetric sites, a failed
  action, guard-band ambiguity and loss of precision. Compare exact matches,
  best RMS bounds, maximum site errors, rank gaps, shifts and classifications.

Run all five families across types with fixed overrides and scale-adjusted
resolved counterparts. Record every decision including refusals. Disabled
SCF must give `undetermined` plus warning and unchanged off computation on
detection failure. Freeze no default until the part A calibration and owner
review, following [M3](scf.md#scf-05-calibration).

### B. Character and matrix certificates

Check [Serre](../references/bibliography.md#serre-1977), §§2.2–2.3 pp. 13–17
Prop. 4, Cors. 1–3, Thms. 3–5; §§2.4–2.5 pp. 18–20 Prop. 5 and corollaries,
Prop. 6, Thms. 6–7, Prop. 7; §§2.6–2.7 pp. 21–24 Thm. 8 versus Prop. 8;
Ch. 4 pp. 32–34; §13.2 pp. 106–109 Thm. 31, Props. 38–39. Distinguish
species, row and real-form tests. [Dixon](../references/bibliography.md#dixon-1967)
pp. 446–447 (1)–(2) checks the central normalization, not a modular recovery
(pp. 447–449 (3)–(9)) or a matrix construction.

Rebuild multiplication from independent operation products and permutations,
not from the reported multiplication table. Check identity, inverses,
associativity, closure, generator reachability, disjoint full class partition
and class sizes by centralizer indices. On **complex** rows before pairing:

- For every element and pair check unitary matrices, identity, homomorphism,
  inverse adjoints and trace against the reported class character. Check
  [`SYM-EQ-004`](../formulation/symmetry/point-groups.md#sym-eq-004) by full
  coefficient sums, class-size weighted row products and dual column products
  (zero for different classes, order divided by class size on the diagonal).
  Check inverse-class conjugation, one trivial row, dimension at identity,
  as many rows as classes, sum of squared dimensions equal to order and
  dimension-weighted character sum zero off identity. Norm one certifies
  irreducibility for a verified unitary action.
- Sum matrices over each class; require the scalar in
  [`SYM-EQ-104`](../derivations/symmetry/point-groups.md#sym-eq-104).
  Also count ordered pairs from two classes multiplying to each
  fixed element of a third. Counts must be constant within that class;
  products of central eigenvalues must equal the resulting integer linear
  combination of central eigenvalues. This is a consistency check, not an
  independent oracle for class-space production. Independently build full
  left permutations from the oracle generators. For each proposed model
  solve $\mathscr L_g W=W D(g)$ on generators by exact or high-precision
  nullspace elimination. Require dimension d of the map space for degree d,
  image span of rank $d^2$ and orthogonal, exhaustive species ranges. No
  class multiplication or right splitting in this certificate. Check conjugate partner matching and the average of
  $\chi^{[t]}(g^2)$ (one for a real form, zero for a nonreal pair member).
- For C3, C3h, S6, T and Th check the paired real action against direct
  multiplication of complex scalars. Require real trace equal to the sum,
  norm squared two, and two real columns per occupied copy. Do not apply the
  complex dimension-squared sum to the merged catalogue. In a two-copy test
  take $A=2I$ and $B$ the real planar quarter turn in
  [`SYM-EQ-110`](../derivations/symmetry/point-groups.md#sym-eq-110).
  The real block commutes with both-copy rotations; its deviation from $2I$
  squares to identity with zero trace, so eigenvalues are 1 and 3, twice
  each. Two independent solves of A would incorrectly return only 2.

For both linear groups integrate characters and coefficient products over
the circle with exact Fourier orthogonality, averaging discrete components
separately. Check arbitrary-angle composition, mirror conjugation of rotation
to inverse, inversion parity and commutation. Include absent sigma minus,
pi, delta, higher frequencies and an angle not a rational multiple of pi.
For O(3) compare characters to the sum of axial weights at arbitrary rotation
angle, check inversion and integrate products using normalized angle weight
$2\sin^2(\theta/2)/\pi$ on $[0,\pi]$ for proper rotations. Verify dimension
recovery for all tested shells including Cartesian radial traces.

### B. AO and metric oracles

Evaluate M2 functions directly at generic points and inverse images with
mpmath, independently of polynomial transformation. Test rotations and
reflections, inversion, site exchange, repeated shells, contracted and
uncontracted s through the highest supported degree, both kinds. Include
spherical p order x,z,y and normalized Cartesian d cross terms. Check
[`SYM-EQ-006`](../formulation/symmetry/point-groups.md#sym-eq-006), all
products, metric conservation, and the harmonic intertwiner. Recompute
[M2 integrals](integrals.md) on a rigidly moved geometry. Inserting the
source-to-target matrices on both target one-electron slots or all four
target ERI slots must recover the source S, kinetic, attraction and ERIs.
Include a nonsymmetry rotation so a missing center permutation or inverse
cannot pass on isotropic shells alone.

Check projector adjoints, multiplication and completeness, copy counts by
trace, adapted metric identity, row transport and zero forbidden blocks.
Compare ranges to independent nullspaces of simultaneous generator
intertwining equations. Include a nonorthogonal Cartesian example with
$T_g^TT_g\ne I$, exact duplicate shells, and synthetic truncation breaking
closure. A passing overlap metric alone must not admit the last case.
Also accept a nonempty invariant cut: two exchanged normalized s functions
with overlap 3/4, cutoff 1/2, symmetric combination retained. Check equality
at cutoff separately. On atoms include independent s and Cartesian d trace
copies and dependent radial combinations. Check common row combinations,
parity and retained rank. For linear matrix units compare coefficient
extraction to uniform angular quadrature with more than $2\ell_{\max}$
points (no nonconstant product frequency aliases to zero), plus separate
reflection and inversion averages. This integrates continuous products.

## Implementation correctness

- **A:** Perturb individual sites and whole orbits, with resolved defects
  below, inside and above each guard band. Measure actual pair defects and
  shifts rather than inferring them from the perturbation amplitude. Test
  imperfect lines/planes, a near-square with incompatible matches, nonclosed
  permutations, close sites and severe translation loss. Require documented
  refusal on ambiguity, not the first matching subgroup. Verify the output
  geometry is the one used for nuclear and electronic terms when enabled.
- **B:** Compare generated tables to the certificates above, not eigenvector
  phases. Corrupt one multiplication, conjugate sign, class assignment,
  partner column and AO normalization in separate negative tests. Require
  failure of the corresponding identity. Test changed basis on equivalent
  sites and ambiguous spectral splits.
- **C:** At identical projected geometry, basis, rank and branch run paired
  on/off RHF, UHF and ROHF. Compare energies, spin-resolved occupied
  projectors in a common orthonormal frame, spin diagnostics and unordered
  in-class spectra. Rebuild physical Focks, ROHF coupling, energies and
  full residuals from returned AO columns independently of block reduction.
  Verify [`SYM-EQ-010`](../formulation/symmetry/point-groups.md#sym-eq-010),
  row equality, partner degeneracy and counts on every iteration, including
  DIIS. For tiny models minimize the determinant expectation by high-precision
  occupied rotations; reuse the [M3 analytic and broken-branch cases](scf.md#occupation-and-spin-counterexamples).
  A lower broken solution is not a failed energy comparison. Verify the
  exclusion warning and that off reports the group but uses unmodified input.
- Test global ordering across interleaved spectra, tied feasible and impossible
  boundaries, explicit non-aufbau species totals, independent UHF counts,
  ROHF nesting, empty allocations, unknown and repeated labels. Test a zero
  block against a tiny level on a common operator scale, all-zero operators,
  and a tie of one plane and one scalar needing a joint closed/open choice.
  Check stale labels that become invalid; demonstrate why reordered C2v
  mirrors can leave a valid but differently interpreted allocation.
- Require automatic partial filling descent at guess and trial, no descent
  for a feasible whole-copy tie or a full atomic shell. Enumerate competing
  commuting involutions independently; verify maximal order, deterministic
  axes, reported reason and parent, retained projection and fresh labels.
  Compare against explicit subgroup runs on the same branch. Test a requested
  finite embedding, unavailable subgroup, disabled controls and explicit split
  error. Check OH pi cubed and atomic B/C 2p, plus Ne staying in O(3).
- Verify same-context file → archive → replay after deleting the source,
  including automatic descent and a source whose guess differs from its
  result. Accept partner rotations preserving copy projectors. Reject broken
  partners, ROHF open/closed overlap, changed geometry, use flag, catalogue,
  precision or checksum. Verify fresh history and deferred restart order.
- Exercise the [coordinated migration](../design/symmetry.md) on every
  milestone's inputs, echoes, comparisons, samples, file and record restarts.
  Include the M3 water outer v2/inner v1 self reference. Verify explicit off,
  historical-off output without invented fields, preserved relative paths,
  exact original numeric bits/text, side-car bytes, digests and external
  results. Mutate either schema identity, nested version, unrelated version,
  coordinate, coefficient or hash separately and require rejection. Test
  repeated one-thread runs, inline-limit boundaries, complex pairs, class
  mappings, basis/rank reporting and absence of standalone ERI allocation.

### Precision and decision record (proposed)

Run binary32, binary64, enabled binary128, MPFR-256 and MPFR-512, including
[hostile contexts](README.md#hostile-environment). For exact fixtures require
symbolic differences zero. For numerical comparisons use a higher-precision
oracle on the **same parsed input**, double oracle precision until changes
are below one tenth of the allocated budget. For well-conditioned products
propagate $qu/(1-qu)$ with unit roundoff $u=2^{-p}$ and dot length q through
absolute operand products, adding reference uncertainty and propagated input
errors. For subspaces propagate the measured backward defect divided by the
separating gap; compare whole degenerate ranges. Independently measure
residuals against the [design gates](../design/symmetry.md); record maxima,
condition estimates, failed splits and sensitivity to t. Calibrate gates
on a separate set before acceptance, not by relaxing failed cases.

For SCF compare tightened same-branch runs as well as defaults, separating
rank, branch, roundoff and stopping effects. Estimate the latter from changes
on tightening and independent stationary solutions, not the last energy
change alone. Record rank, conditioning, residuals, projector distances and
energy differences by type. Test the [M3 binary32 budget](scf.md#precision-per-type-proposed)
as a hypothesis, not a new approval. Freeze per-observable margins only after
owner review of these measurements.

## D. Regression and sample plan (proposed)

Use [regression rules](../../regressions/README.md) under `regressions/M000004/`.
Use shared XYZs with construction records for new geometries. Use explicit
resolution larger than recorded coordinate rounding for irrational positions,
checking site separation. Proposed neutral STO-3G spherical singlets unless
otherwise specified; check basis availability before freezing.

| Case | Group | Purpose |
| --- | --- | --- |
| `sym-rhf-water` | C2v | Existing water, on/off and restart |
| `sym-rhf-c3-pair` | C3 | Two staggered H triangles, explicit finite counts, coupled real planes |
| `sym-rohf-oh-auto` | Cinfv → C2v | Partial pi shell, automatic descent |
| `sym-rohf-b-auto` | O(3) → D2h | Doublet, partial atomic p shell |
| `sym-rhf-ethylene` | D2h | Planar symmetric ethylene, inversion |
| `sym-rhf-ammonia` | C3v | Pyramidal, occupied doublet of spatial rows |
| `sym-rhf-methane` | Td | Tetrahedral triple, whole-copy filling |
| `sym-octahedron` | Oh | Six H sites on signed axes, standalone adaptation |
| `sym-icosahedron` | Ih | Twelve H vertices, standalone group certificate, long if needed |
| `sym-rhf-hf` | Cinfv | Hydrogen fluoride, pi partners |
| `sym-rhf-n2` | Dinfh | Nitrogen, gerade and ungerade partners |
| `sym-uhf-o2`, `sym-rohf-o2` | Dinfh | Triplet, complete parallel-spin open pi pair; specify counts if needed |
| `sym-rohf-oh-partial` | Cinfv | Doublet, explicitly demand one beta pi column; reject |

Use `input.json` and `comparison.json` per case. Check spin counts, ranks,
block dimensions and label assignments exactly (separate executable checks
for fields outside harness support), geometry and energies with calibrated
absolute budgets and invariant occupied densities, not individual partners.
For the C3 case use two coaxial equilateral H triangles of radii 1.5 and
2 bohr, separated by 2 bohr and twisted by 20 degrees. Unequal radii and
the twist remove exchange and common mirrors. Use one s per site, giving
two scalar and two paired copies. Discover labels on that ordered geometry;
request one scalar column and one complete plane per spin. Require success,
nonzero skew coupling above arithmetic noise in the fixed adapted frame
(check the core and physical Fock), agreement with an independent full
real solve and doubled Hermitian spectrum. Confirm coupling and convergence
before freezing; do not rotate copies to diagonal form before this check.

For neutral OH doublet with the available spherical STO-3G basis, validate
three sigma plus columns and a pi pair first. Supply in this order:

```json
{"occupations":[{"species":"sigma+","alpha":3,"beta":3},{"species":"pi","alpha":2,"beta":1}]}
```

Totals are five and four. Require `invalid_input` in `expected_errors` at
`symmetry.occupations[1].beta` specifically for splitting the beta plane,
not syntax, totals or missing basis. No failure reference.
Record producing commit, scalar and constants for successful self references;
keep external evidence separate. Rerun lower milestones. Use measured speed
labels. Under `samples/M000004/` propose `sym-detect-methane`, `sym-rhf-ammonia`,
`sym-rohf-oxygen-counts`, `sym-uhf-oh-off` with self-contained inputs, run
instructions, no reference values per [sample rules](../../samples/README.md).

## D. Black-box comparison (proposed)

No M4 external run or external interface review yet. Follow the
[M3 protocol](scf.md#black-box-comparison-proposed-protocol) and
[policy](../../SOURCE_INDEPENDENCE.md#black-box-numerical-validation).
Before use confirm each public call in the installed release's user/API
documentation without source links. Use PySCF as a separate numerical
validator only. No package internals, generated intermediates or external
character tables.

- Supply the same projected bohr geometry, explicit ordered basis, spherical
  convention, charge and spin difference to `gto.M`. Compare `symmetry=False`
  with `symmetry=True`; record public `topgroup` and working `groupname` if
  documented. Validate AO mapping with overlap and kinetic integrals from
  `Mole.intor` and common axes before comparing matrices.
- Use public `scf.RHF`, `scf.UHF`, `scf.ROHF`, `kernel`, `converged`, `e_tot`,
  `make_rdm1`, and `spin_square` for UHF. For matching working groups test
  `irrep_nelec` where supported and `symm.label_orb_symm` on returned
  `mo_coeff` with documented molecule symmetry data and `mo_occ`. Match
  representations by axis action and occupied subspaces, not name spelling.
  If only a subgroup is available, restrict the MahoQC character to it and
  take character inner products for comparison where the mapping is known;
  otherwise compare only common scalar observables and matched projectors.
  A subgroup result cannot verify the full non-Abelian decomposition.
- Record version, input, rank, actual groups, settings, convergence, energy
  in hartree and absolute differences, tightening and branch tests. Start
  with M3's [binary64 comparison controls](scf.md#black-box-comparison),
  one thread, no density fitting; do not compare unlike ROHF orbital energy
  conventions or force a partial occupation. Mark unmatched branches and
  unsupported features explicitly. Reduce discrepancies to analytic or
  independent high-precision tests before revising any MahoQC result.
