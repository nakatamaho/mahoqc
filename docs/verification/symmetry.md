# Verification plan for `symmetry` and symmetry-constrained SCF

M4 A–D verification plan. See the [part A record](#implementation-record-part-a) for measurements. Require independent evidence at each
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

<a id="implementation-record-part-a"></a>
## Implementation record, part A

2026-12-12, base `34b9ae9` plus working-tree changes. The implementation
uses the approved [source review](../notes/symmetry/m4-symmetry-notes.md)
and [independent derivation](../derivations/symmetry/point-groups.md), not
another program or its numerical output. The [module](../../modules/symmetry/src/geometry.cpp)
uses [candidate search](../../modules/symmetry/src/candidates.hpp), [shared
fit](../../modules/symmetry/src/fit.hpp), [group checks](../../modules/symmetry/src/group.hpp)
and [requested fits](../../modules/symmetry/src/realize.cpp). The [standalone
program](../../apps/symmetry/main.cpp) has its own schema boundary. B–D are
not acceptance claims here.

The [symbolic check](../../tools/symbolic/verify_symmetry.py) proves the
axial relations by angle addition and induction. For the rational rectangle
it checks all 24 permutations, the centered Gram identity, both normal
signs, lift products and equality of the fixed-space nullspace and group
projectors, including orthogonality and idempotence. For the lifted hexagon
it separately checks the twelve maps at 192 and 384 bits: maximum plane
miss $4.99999999167t$, rejected minimum RMS at least $2.35702t$, two
survivors. At offsets two and four both polar completions have the same
minimum RMS but different maxima; compare the smaller maximum, not an
arbitrary solver completion. This last check is numerical, not a proof.

The [independent driver](../../tools/reference/symmetry.py) builds finite
clouds from generators or polyhedral vertices and certifies their full
stabilizers by oriented Gram-matched frames. In `basic`, `poly` and `all`,
compare conjugated matrices, target lists and determinant signs after
reflection, rotation, translation, reordering and site/orbit perturbation.
Reconstruct the discrete products from those lists and signs. The
[executable checks](../../apps/symmetry/tests/geometry.py) include the judge's
four-site rank and six-site collision cases, nonclosure, a failed linear
fit, separation, subgroups and a forced C4 projection to a higher D4h
stabilizer. The [thin SVD test](../../modules/linalg/tests/test_symmetric_eigen.cpp)
uses rectangular integer matrices with orthogonal rows or columns and
known lengths, including zero.

### Calibration (proposal, not frozen)

GCC 15, Release `build/pi-full-release`, OpenBLAS ILP64, MPLAPACK
`f1575f6`, one numerical thread, both optional precisions enabled. Commands:

```bash
nice -n 19 cmake -S . -B build/pi-full-release -DCMAKE_BUILD_TYPE=Release -DMAHOQC_ENABLE_BINARY128=ON -DMAHOQC_ENABLE_MPFR=ON
nice -n 19 cmake --build build/pi-full-release -j4
nice -n 19 python3 tools/symbolic/verify_symmetry.py
for bits in 24 53 113 256 512; do
    nice -n 19 python3 tools/reference/symmetry.py build/pi-full-release/bin/mahoqc-symmetry calibrate "$bits"
done
```

`calibrate` re-parses inputs and output decimals at the job precision,
measures shifts and mismatches at $2p+100$ bits and twice that, and
requires agreement within $b/10$. The first MPFR-512 run on the rotated
thin cloud exhausted the Euler search **on identity**. Forming a cross
covariance squares the small singular scale and can lose the sign of the
normal. Identity is its own exact zero-error witness; test it directly
without a covariance or a relaxed gate.

Use $r=16e^{3/4}$ below. The scaled rectangle uses $t=r\sqrt{2}$, the
scaled hexagon $t=r$, translated override $10^{-3}$ or $2r$, triangle
override $10^{-3}$ or $\max(10^{-8},2r)$. Thin heights are the judge's
pattern scaled to maximum misses $0.6t,t,1.2t$, with $t=10^{-3}$ or,
after rotation, $8r$ ($0.002$ for binary32). A deliberate translation
loss test sets $t=e$ bohr. All lengths here are in bohr.

All 95 decisions agreed with the specified expectations (78 accepted,
17 refused). Here R means insufficient arithmetic resolution, G the
unresolved rank guard. Slash-separated entries follow the case order.

| Case | binary32 | binary64 | binary128 | MPFR-256 | MPFR-512 |
| --- | --- | --- | --- | --- | --- |
| Rectangle, fixed and scaled | D4h | D4h | D4h | D4h | D4h |
| Lifted hexagon, fixed/scaled | R/Cs | Cs/Cs | Cs/Cs | Cs/Cs | Cs/Cs |
| Centered/translated default | D4h/R | D4h/D4h | D4h/D4h | D4h/D4h | D4h/D4h |
| Translated, both overrides | D4h | D4h | D4h | D4h | D4h |
| Triangle, exact/rounded | D3h/D3h | D3h/C2v | D3h/C2v | D3h/C2v | D3h/C2v |
| Rounded, both overrides | D3h | D3h | D3h | D3h | D3h |
| Thin, both sweeps | Cs/G/C1 | Cs/G/C1 | Cs/G/C1 | Cs/G/C1 | Cs/G/C1 |
| Deliberate loss | R | R | R | R | R |

| Bits | Largest accepted b/t | Largest shift/t | Largest mismatch/t | Scaled hexagon mismatch/t | Rotated thin C1 shift/t |
| --- | ---: | ---: | ---: | ---: | ---: |
| 24 | 0.13936 | 0.848652 | 1.69729 | 0.007594 | 0.001349 |
| 53 | 0.00183105 | 0.848530 | 1.69706 | 1.4781e-5 | 1.9367e-5 |
| 113 | 5.58794e-8 | 0.848528 | 1.69706 | 7.4347e-10 | 3.2927e-10 |
| 256 | 9.67006e-19 | 0.848528 | 1.69706 | 1.2235e-20 | 1.8877e-20 |
| 512 | 5.24215e-38 | 0.848528 | 1.69706 | 5.3686e-40 | 2.7524e-40 |

For the unrotated thin cloud the singular lengths are 6, $\sqrt{8}$ and
$\sqrt{2}$ times the maximum miss. Thus the smallest retained singular
gap to zero in the C1 cases decreases linearly with t, while the one for
the planar cases stays near $\sqrt{8}$; rotating does not improve that
conditioning. In the lifted hexagon the rejected RMS values, rather than
a projector split on all twelve permutations, resolve the ambiguity.

**Proposal to the owner:** retain the [design defaults](../design/symmetry.md),
including the one-t shift and two-t mismatch gates, four-t pair screen,
$b<t/4$ and the arithmetic factor 32. The rectangle exercises most of the
physical budget without entering a guard. The binary32 translated cloud
has $b/t$ about 0.279 and its scaled override halves that ratio. Increasing
t globally to hide that refusal would conflate arithmetic and input
uncertainty; increase precision or give a justified input resolution instead.
These cases do not prove bounds for arbitrary shapes or freeze defaults.

<a id="geometry-review-holdouts"></a>
### Geometry review holdouts

2026-12-13 JST, same Release build and one thread. The original calibration
was rerun with an independent b calculation from the parsed sites and both
**guarded** shift and mismatch tests. All 95 decisions were unchanged.
The original identity shortcut did not protect nonidentity permutations.
The new [bound and witnesses](../derivations/symmetry/point-groups.md#bounds-and-direct-fits-for-part-a)
are tested by `focused` and `holdout` in the [driver](../../tools/reference/symmetry.py).
Run the calibration loop above with each of these mode names in place of
`calibrate`. `focused` is in default CTest. It includes the H,H,C,C half
turn (binary64 height 3e-10 bohr, scaled at the other precisions), the
near-reversal and exact controls, a rejected higher mirror, indexed C1
separation, multiple rectangle orders for C4, C4v and D4h, tetrahedral
tied line fits, rotated Td and allene axes, and a noisy C2v fit checked
by projecting away an orthonormal basis of the generator constraint rows
on the actual input. Compare displacement vectors, not just fixed sites.

`holdout` rotates H,H,C,C at heights $0.6t,t,1.1t,3t$ with $t=r\sqrt{90}$.
All five precisions gave C2h, unresolved rank, C2, C2, respectively, with
the double exchange present on every success. Translate the unit square
and octahedron along x to target $b/t=0.24,0.26$. All ten below passed
(D4h, Oh), all ten above refused insufficient resolution. No unexpected
failures in these 40 decisions. Maxima below compare conversion to the
original decimals (all translations), serialized center to the centroid
of rounded sites, and serialized shifts and site errors to the guarded
limits (accepted translations). They include decimal serialization effects.

| Bits | Conversion/b | Center/b | Shift/(t−b) | Mismatch/(2t−b) |
| --- | ---: | ---: | ---: | ---: |
| 24 | 0.019081 | 0.004248 | 0.009890 | 0.003924 |
| 53 | 0.006410 | 0.005208 | 0.001645 | 0.001424 |
| 113 | 0.006410 | 0.0001711 | 5.404e-5 | 4.668e-5 |
| 256 | 0.01778 | 0.0003334 | 0.0001053 | 9.092e-5 |
| 512 | 0.007995 | 0.0001194 | 3.769e-5 | 3.255e-5 |

For solver and action defects run `OPENBLAS_NUM_THREADS=1` with
`build/pi-full-release/modules/symmetry/symmetry_test_geometry` first
without arguments, then with `512`. The [typed test](../../modules/symmetry/tests/test_geometry.cpp)
uses tilted C2 pairs, a thin four-site geometry, a five-site cloud with a
center and six sites with a third pair. Divide each Frobenius defect by
$qe/(1-qe)$, **without** the proposed 32. Report maxima for products and
frame orthogonality (q=3), initial coordinate SVD (larger of reconstruction
relative to leading singular value and both orthogonality defects), and
averaged projector eigenpair residual (last two q=site count). The final
column is the minimum retained singular gap in units of L. The smallest
projector gap exceeded 0.99999. These are measured working-precision
residuals, not independent forward errors or a guarantee for thinner inputs.

| Bits | Product | Frame | SVD | Projector | Minimum span gap |
| --- | ---: | ---: | ---: | ---: | ---: |
| 24 | 2.148 | 0.421 | 1.864 | 0.709 | 5.1934e-4 |
| 53 | 2.722 | 0.553 | 0.927 | 0.612 | 1.4726e-10 |
| 113 | 2.134 | 0.632 | 1.914 | 0.879 | 4.1852e-24 |
| 256 | 3.102 | 0.662 | 1.178 | 0.683 | 2.1690e-56 |
| 512 | 2.812 | 0.667 | 1.140 | 1.179 | 3.4554e-114 |

These observations do not bound the errors or freeze the proposed factors.
The post-realization search distance $8b$ and separation $33b$ are distinct
from input detection defaults. Only the fixed-site gate certifies the
returned coordinates, including axial reversal; no second projection.

<a id="requested-action-review-round-4"></a>
### Requested action review, round 4

In [focused](../../tools/reference/symmetry.py), offset C by $240e$ along
an H pair and by $(600e,\pm600e)$ across it. For C2 and C2v compare against
a feasible projection: move every paired x coordinate to put the midpoint
at the centroid and move C onto that bisector, preserving the bend. The
squared displacement in units of $e^2$ is $2(80)^2+160^2=38400$ at $t=100e$,
or $4(48)^2+192^2=46080$ with the additional O pair at default distance.
As a refusal control, scale one of two orthogonal equal-length columns
by $1-384e$: both line projections separate the sites but the spectral gap
is between two and four allowances for four sites. For the two exact bent
triples the pair and offset are perpendicular. Require rounding-only motion,
both mirror maps and the action on the original sites in all six orders
at 24 and 53 bits.

<a id="requested-action-review-round-3"></a>
### Requested action review, round 3

Compare ordinary detection and every contained request field for field
except `requested_group` for transverse offsets $(300e,-300e)$ and
$(192e,0)$, and a resolved bend. Use tight overrides to exercise the older
forced-fit controls independently of ordinary detection. Check both lifts
when a proposed line fails fixedness. Test malformed constant maps through
both selectors. For rotated distorted D2d compare with a feasible undistorted
orbit; for reversed radial D3h compare with the analytic radius (mean of
three radii), unchanged axial half-length and common centroid translation.

The focused Release checks passed at all five precisions, including the
$100e$ override forcing realization of the thin involutions and the C2v
kernel mirror. Both `requests` jobs passed (24 and 53 bits). This verifies
the named assignments, not global convergence of multistart.

### Requested action review, round 2

At 24 and 53 bits require rounding-only motion for thin mirrors and half
turns, nearly equilateral paired triangles and exact integer Td and Oh.
For distorted polyhedra check the cost against a known feasible regular
orbit and test regularity. Compare rotated rectangles with their analytic
square, including a central atom first or last, and compare reordered D3h
results after undoing the permutation. At 53 bits select index 2 on both
sides of a higher-symmetry fallback: it must be the positive-normal mirror.
Exercise missing and malformed finite tables by name and generators in the
[typed test](../../modules/symmetry/tests/test_geometry.cpp).

On 2026-12-13 JST both `requests` jobs and the [symbolic pair residual
identity](../../tools/symbolic/verify_symmetry.py) passed in all four
reconfigured default suites. The latter reduces the polynomial cost
difference modulo the unit-axis constraint, including both involutions.
GCC Debug `pi-dev` and Clang Release `pi-clang` passed 192/192 each;
GCC Debug `pi-full` and Release `pi-full-release`, both with binary128
and MPFR, passed 273/273 each. No skips or timeouts. A separate Release
binary32 sweep of the perturbed D3h case passed all 120 orders. The largest
site difference after undoing the permutation was $8.15\times10^{-7}$ bohr
(rounded up), below the unit-scale q=3 gate. These are regression checks,
not a new calibration or a global optimality claim for coupled frames.

### Review build evidence (2026-12-13 JST)

Default CTest, four reconfigured builds, four build jobs and two test jobs:
GCC Debug `pi-dev` and Clang Release `pi-clang` each passed 190/190;
GCC Debug `pi-full` and GCC Release `pi-full-release` each passed 271/271
with binary128 and MPFR enabled. No skips or timeouts. The slowest focused
case in `pi-full` took 5.00 s; the slowest symmetry case took 7.23 s.
A separate Release sweep checked both the higher D4h stabilizer and the
projected coordinates for all 24 rectangle orders, three requests and five
precisions (360 successes). The `long` suite was not requested in this round.

### Build evidence (2026-12-12)

Reconfigured and built with at most four jobs and ran default CTest with
`-j2 --output-on-failure` and the German locale available: GCC Debug
`pi-dev` 187/187, Clang Release `pi-clang` 187/187, GCC Debug `pi-full`
264/264 and GCC Release `pi-full-release` 264/264. Both full builds enabled
binary128 and MPFR. No skipped tests or timeouts. The longest symmetry
test in `pi-full` took 10.07 s wall time on the shared host.

In addition, run the calibration command above with `basic` in place of
`calibrate` for all five precisions. The Release checks passed. Extended
checks passed using `all` for 24 and 53 bits (66 finite fixtures, each
exact and perturbed, plus the continuous cases) and `poly` for 113, 256
and 512 bits (all seven polyhedral groups). The first binary32 S4 input
contained a spurious nonzero residual of a right-angle cosine below the
binary32 range. Remove only reference-roundoff zeros in generated sites
at 256 times the **oracle** spacing, not at working precision; both full
axial sweeps passed after that fixture correction. This did not change
production code or tolerance rules. The extended high-precision axial grids
are registered under `long` when enabled, not included in the counts above
and not run here.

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

<a id="implementation-record-part-b"></a>
## Implementation record, part B

2026-12-13 JST, base `c39b6af` plus working-tree changes. The
[public interface](../../modules/symmetry/include/mahoqc/symmetry/species.hpp)
returns owning species, shell maps and row-major **block order** (copy
fastest; matrix storage remains column-major). [Class multiplication and
regular restrictions](../../modules/symmetry/src/species.cpp) use the A
ordering and independently recheck the discrete algebra. The [shell action](../../modules/symmetry/src/shells.hpp)
uses [QR](../../modules/linalg/include/mahoqc/linalg/qr.hpp) on harmonic
columns. [Adaptation](../../modules/symmetry/src/adapt.cpp) uses the
span of the [M3 reduction](../../modules/scf/src/scf.cpp), with symmetry-only
[frame refinement](../design/symmetry.md#clarified-in-implementation-m4-part-b).
[Standalone basis jobs](../../apps/symmetry/catalogue.hpp) request only S
from [M2](../../modules/integrals/src/mcmurchie_davidson.hpp). No change to
A detection, its proposed defaults or the SCF input version.

Reproduce using a Release build with one numerical thread, substituting the
program path and 24, 53, 113, 256 or 512 for `PROGRAM` and `BITS`:

```text
python3 tools/reference/symmetry_species.py PROGRAM small BITS
python3 tools/reference/symmetry_species.py PROGRAM poly BITS
python3 tools/reference/symmetry_species.py PROGRAM axial BITS
python3 tools/reference/symmetry_ao.py PROGRAM molecules BITS
python3 tools/reference/symmetry_ao.py PROGRAM benzene BITS
python3 tools/reference/symmetry_ao.py PROGRAM continuous BITS
python3 tools/reference/symmetry_ao.py PROGRAM shells BITS
python3 tools/reference/symmetry_ao.py PROGRAM boundary BITS
```

The [finite oracle](../../tools/reference/symmetry_species.py) constructs
axial models from cyclic weights and reflection, and polyhedral models
from rotations, quotient permutations, field conjugation, cosets and
traceless quadratics. It compares signatures, not phases. `poly` includes
Ih; `axial` singles out D31h; `all` uses the extended A grid. Elimination
along generator edges leaves exactly one arbitrary row of length d in a
regular intertwiner. Non-tree edges test consistency; the Gram of all
resulting columns tests the ranks and mutual orthogonality. Count both
complex members. The finite checks include the two-copy skew example.

The [AO oracle](../../tools/reference/symmetry_ao.py) computes normalized
s and p overlaps from Gaussian moments on the reported sites, evaluates
higher harmonics by Legendre derivatives and checks partner action at
inverse images. On the small molecules it eliminates generator constraints,
checks the nullity against copy counts and verifies transport of each
returned copy. The complex scalar case has twice as many real intertwiners.
Atomic matrices use angular interpolation; discrete orthogonality of Fourier
weights checks the continuous characters. The axial quadrature includes both
mirror components. [Typed tests](../../modules/symmetry/tests/test_species.cpp)
include an actual Cartesian d spectral cut through a multiplet, the
invariant exchanged pair, dependent radial copies, guarded splits and
pullback of S, kinetic, attraction and the ERI on a moved d pair. Only the
covariance test requests ERIs. The standalone size control uses 252 AOs.

<a id="part-b-review-holdouts"></a>
### Part B review holdouts

Run the AO driver with `split` (default) and `polarized` (`long`) at 24 and 53 bits. Require
full ranks and complete blocks in both kinds for eclipsed benzene rings
(2.64 and 4.70 bohr, D6h, 6-31G, 6-31G* and cc-pVDZ) and ethylene
(D2h, cc-pVDZ). These are interface regressions at the unchanged production
metric and closure gates, not independent overlap oracles. Check the
returned frame against an analytic symmetric retained line and a singular
negative control. For repeated axial degrees check frequency and parity
counts. Damage a C3 partner or duplicate a label and require refusal.
The finite oracle must reject a scalar product defect strictly between
its degree and order gates; group sums still use order.

### Part B development measurements

GCC Release, `pi-full-release`. These are development observations, not
frozen bounds. For the seven polyhedral groups and D31h, report the largest
Frobenius matrix product error divided by the unit gate at q = degree.
For STO-3G water, ammonia, methane, two twisted triangles and benzene,
report the maximum adapted metric defect divided by the q = AO count gate.
The maximum overlap condition estimate was 21.12 (rounded up, methane).
The numerical oracles parse at working precision, then use at least
$2p+100$ bits; the independent overlap check repeats at twice that precision
with a tenth-budget guard. Matrix product checks use exact integer sums
on a finer fixed-point grid. The columns below are rounded up.

| Bits | Polyhedral | D31h | Adapted metric |
| --- | ---: | ---: | ---: |
| 24 | 0.094 | 0.063 | 0.134 |
| 53 | 0.063 | 0.094 | 0.145 |
| 113 | 0.063 | 0.061 | 0.145 |
| 256 | 0.126 | 0.058 | 0.116 |
| 512 | 0.063 | 0.094 | 0.129 |

The synthetic intermediate gap of three allowances and the chain spanning
four allowances are both refusals. No tolerance was raised. The tests do
not certify arbitrary conditioning, freeze the gates or supersede the A
resolution study. Source fidelity rests on the [prior review](../notes/symmetry/m4-symmetry-notes.md),
not numerical agreement; no external QC validator was used.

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

<a id="implementation-record-part-c"></a>
## Implementation record, part C

2026-12-13 JST, base `e59101d`. The AI-assisted implementation uses the
[prior source review](../notes/symmetry/m4-symmetry-notes.md), the
[covariance and paired-block argument](../derivations/symmetry/point-groups.md#sym-eq-109)
and the [SCF contract](../design/symmetry.md#c-scf-contract). No independent
rereading of the literature or external QC calculation is claimed here.

The [solver](../../modules/scf/src/scf.cpp) checks spin projectors and
physical Focks in B's fixed frame. [Block reduction](../../modules/scf/src/blocked.hpp)
checks forbidden entries and aligned row differences against the retained
spectral scale, then solves and lifts. The unaveraged retained operator
supplies the physical commutator and DIIS history. [Typed cases](../../modules/scf/tests/test_scf.cpp)
include an exactly zero ROHF tie requiring a joint choice, a separated
plane below a tiny scalar, an outgoing trial obstruction with a two-step
cap, a forbidden row difference, and two paired copies with a purely skew
coupling. The latter has eigenvalues −1 and +1 twice each, not four zeros.
During development this test exposed double counting of a paired defect;
the off-diagonal comparison now runs once for the pair.

[Executable tests](../../apps/scf/tests/symmetry.py) reuse [M3 determinant
and physical residual reconstruction](../../apps/scf/tests/test_mahoqc_scf.py)
and its independent H2, HeH+ and OH references. They check allocation,
column labels, forced projection, full and restricted finite embeddings,
partial shell descent, explicit refusals, same-context restart and archive
replay. A permutation inside the Ne p shell passes; exchanging a p and s
column with an updated checksum fails despite preserving the total occupied
space. Restart tests also run in the hostile numerical environment.

Development measurements, GCC Release, one numerical thread, STO-3G.
Run `ctest --test-dir build/pi-full-release -V -R scf-symmetry`.
For the common ten paired comparisons (H2, Ne, UHF/ROHF Li, water,
ammonia in C3v and requested C3, methane, rectangular H4 and a C3 pair
of twisted triangles), ranks 2–9, maximum overlap condition 21.12. The
table gives rounded-up maxima: enabled final residual, an upper bound
on the orthonormal density distance (largest overlap eigenvalue times AO
Frobenius difference, including spin sum), and absolute total energy
difference in hartree. Off uses the enabled projected geometry. These are
same-branch measurements, not independent correctness proofs.

| Bits | Residual (hartree) | Density distance bound | Energy difference |
| --- | ---: | ---: | ---: |
| 24 | 1.77e-5 | 6.11e-5 | 2.01e-5 |
| 53 | 4.69e-12 | 7.51e-13 | 5.01e-14 |
| 113 | 2.59e-25 | 2.06e-26 | 4.94e-32 |
| 256 | 1.33e-58 | 5.47e-58 | 4.44e-75 |
| 512 | 5.76e-122 | 1.11e-120 | 1.92e-152 |

Separate D6h benzene, rank 36, condition below 14.68: binary32 and
binary64 energy differences respectively 3.3e-4 and
2.3e-13 hartree; density bounds below 3.79e-4 and 7.50e-13. Wider benzene
runs are registered only with `MAHOQC_ENABLE_LONG_TESTS`. No M3 threshold
or A detection default changed. No new observable margin is frozen.

<a id="part-c-review-holdouts"></a>
### Part C review holdouts

Require D6h 6-31G benzene (radii 1.39 and 2.47 angstrom) to converge at
binary64 for neutral RHF and both doublet cation methods without weakening
the operator checks. Separate AO covariance, contraction and projection
roundoff on the first physical operator. Check the public block boundary
with one normalized AO: identity gives two electrons and energy −2 for
core −1 and zero ERIs; zero and doubled transforms must fail.

At the binary64 RHF core density, recontracting the same stored integrals
in extended precision gave a half-turn AO covariance defect of 1.32e-14
hartree, versus 9.80e-14 for ordinary summation. The contraction difference
had spectral norm 1.15e-13 in AOs, 2.15e-11 after projection, 1.81e-11
in just the six lowest overlap modes. The projection arithmetic itself
contributed only 2.20e-14. The forbidden defect was 9.60e-12 against
4.22e-12; the extended contraction gave 5.22e-13 and binary64 compensated
sums about 8.0e-13 under extended projection. These are numerical isolation
checks, not independent integral references. With compensation all three
methods converged at binary64 (core descent) and binary32 (neutral full
group, ions descending at trial 1). Run `split` for RHF and `split-ions`
(`long`) for the cations. The wider binary32 tie band changes filling;
these are not cross-precision branch matches.

Descent can select a different SCF branch or orientation. In the independent
binary64 review eight of 28 descent pairs starting separately from core
differed by more than the energy stop (up to 0.007826 hartree). Starting
unblocked from the enabled occupied spaces on the projected sites instead
gave differences at most 5.70e-13 hartree. Agreement is claimed only on the
same branch; equal energies alone do not establish equal occupied spaces.
This comparison used test guesses, not cross-mode file restart.

The [migration](../../tools/mahoqc_regression/migration.py) covered 36
case inputs, 11 samples and 106 self references. All 40 M3 success
archives retain their old numbers and coefficient and density hashes.
[Migration tests](../../tests/test_regression_tools.py) include the nested
water echo, non-schema mutations, missing echoes, errors and both restart
selectors. Part D regressions and external validation remain separate.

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
