# The `symmetry` module, `mahoqc-symmetry` and SCF integration

Status: Accepted by the owner on 2026-12-13 with milestone M4. The
`symmetry` module, `mahoqc-symmetry` and the SCF integration implement it,
and it is normative. See [scope and sources](../notes/symmetry/m4-symmetry-notes.md)
and [formulation](../formulation/symmetry/point-groups.md). Choices below are
**(proposed)** unless marked as owner requirements. Parts A and B implement geometry and the standalone catalogue and adaptation. Part C integrates them into SCF.

## What passes from A to B to C?

For ammonia, A finds the threefold axis and mirrors, records how they move
the hydrogens and returns projected coordinates (the nearest coordinates
obeying those fixed operations). B uses those moves to
construct orbital combinations. For example, the nitrogen p shell contributes
one axial orbital and a transverse pair. C solves for the pairs together:
occupying one pair adds two columns per occupied spin. It returns real AO
coefficients and labels. Detection and calculation are separate: by owner
decision SCF normally uses the full detected group, but reports it even
when switched off, when a subgroup is requested or when filling forces a
smaller group. Off uses the original geometry. Otherwise even a subgroup
uses the full projection, including for nuclear repulsion, in the input axes.

## Interfaces and ownership (proposed)

Register `symmetry` at layer 2 in [architecture](architecture.md) at activation.
It uses only public `core`, `linalg`, `system`, `basis` interfaces, not I/O,
integrals or SCF. `mahoqc-symmetry` adds `io`, runtime and, for basis jobs,
`integrals` and `scf`. `mahoqc-scf` adds `symmetry` to its [M3 dependencies](scf.md).
The application owns all data through the solve. Pass plain block views to
`scf`, which still depends only on `core` and `linalg`. On a partial-fill
signal the application supplies replacement views via a callback; the
solver never calls the symmetry module directly.

- `detect<Real>(molecule, options)` returns an owning `PointGroup<Real>`:
  center, frame, name, rank, finite `Operation<Real>` list (3 by 3 matrix,
  target per source atom), generators, products and inverses or continuous
  rules, residuals and thresholds. `symmetrize<Real>(molecule, group)`
  returns a new ordered molecule, displacements and maximum.
- `decompose<Real>(group)` returns `SpeciesSet<Real>`: the catalogue of
  distinct elementary actions, with traces, matrices and labels or analytic
  rules. `adapt<Real>(group, species, basis, S, X)` returns `Adaptation<Real>`:
  shell maps, the working frame, retained transforms, offsets, dimensions and pairing flags.
  Both calls require the same certified, unmodified A group; pass its
  unmodified catalogue in the same numerical context. Regenerate it for a subgroup.
- Expose `integrals::overlap<Real>` sharing M2 contracted shell assembly;
  standalone must not form ERIs. Both applications use one public
  `scf::reduce_overlap<Real>` extracted from [M3](scf.md#thresholds). Reject
  eigenvalues below $-64e\max(1,s_{\max})$, keep positive values **at or
  above** cutoff (default $64e$), warn on drops and check maximum metric
  defect against $8\sqrt e$. Require nonzero rank; only SCF requires capacity
  for $N_\alpha$. Check retained symmetry before invoking deferred restart.
- `linalg` owns new thin SVD (singular value decomposition retaining only
  the short dimension) and QR (orthogonal triangular factorization)
  helpers. Check dimensions, products for overflow, finite values and both
  triangles before `symmetric_eigen` reads the lower one. Use column-major
  matrices, signed `Index`, typed `Real` math, active binary32, binary64,
  enabled binary128 or runtime MPFR precision; set context in every thread.
  Complex work may use two real buffers. Solve Hermitian problems via the
  [doubled real matrix](../derivations/symmetry/point-groups.md#sym-eq-110).
  In each eigenspace select a unit vector (x,y), remove it and its quarter
  turn (−y,x), repeat; count each pair once. No complex MOs.

## A. Detection and geometry (proposed)

[Beruski and Vidal](../references/bibliography.md#beruski-vidal-2014),
pp. 291–294, especially Fig. 3 p. 293, test candidate elements on the whole
molecule and use inversion for a line. Instead of isotope sets, rotor type,
mass center and inertia, use equal geometric weights, charge and consistent
site permutations. Their unnumbered distance averages, objective and derivative
(pp. 294–295) optimize coordinates after varying tolerance for fewest sets;
we minimize displacement only at fixed action. The ammonia comparison on
p. 296 uses $10^{-4}$ for inertia, not a distance rule.

### Lengths and uncertainty

Use bohr and spacing $e=2^{1-p}$, not unit roundoff $e/2$. Subtract one
atom before pairwise summation for the centroid. Set radius $L=\max_A\|Y_A\|_2$
and input scale $B=\max(L,\max_A\|\mathbf R_A\|_2)$. A single atom skips
length tests, stays fixed and gives O(3). Otherwise propose:

- Arithmetic allowance $b=8(1+\lceil\log_2 N_{\mathrm{nuc}}\rceil)e B$ for
  conversion, centering, differences and norms at logarithmic summation depth.
  If $b\ge t/4$, report insufficient resolution, never inflate t automatically.
- Default $t=16e^{3/4}L$ reserves a quarter of the significant bits relative
  to spacing for conditioning and repeated operations, with a short-vector
  safety factor. Use [M3 typed powers](scf.md#thresholds). An echoed positive
  finite `numerics.thresholds.symmetry_distance` replaces t in bohr to account
  for **input** uncertainty such as rounded XYZ; it does not replace b.

| Type (bits) | Proposed t/L | Maximum shift |
| --- | ---: | ---: |
| binary32 (24) | 1.0265e-4 | t |
| binary64 (53) | 2.9104e-11 | t |
| binary128 (113) | 8.2718e-25 | t |
| MPFR (256) | 4.2868e-57 | t |
| MPFR (512) | 6.8293e-115 | t |

Use the formula. These budgets are not fit error bounds. Freeze defaults
only after [part A cross-type calibration](../verification/symmetry.md) and
owner review, as in [M3](../verification/scf.md#scf-05-calibration). Require
minimum separation above $4t$ for unique matching within $2t$. Guard length
boundaries on both sides by b, pair differences by $2b$. A final decision
inside a guard is unresolved; keep borderline candidates until tested.

**Owner decision 2026-12-13: defaults frozen.** After parts A–D and the
cross-type calibration in the [verification record](../verification/symmetry.md),
the defaults above are final: $t=16e^{3/4}L$, $b=8(1+\lceil\log_2 N\rceil)eB$
with $b<t/4$, maximum shift $t$, mismatch $2t$, pair screen $4t$, and the
arithmetic factor 32 of the [arithmetic gates](#arithmetic-gates).

### From candidates to one action

1. Fit a line, then if needed a plane, through the centroid by least squares (thin SVD of
   centered coordinates, not squared small singular values). Require separated
   spans and test maximum perpendicular miss against t. On a line use z
   along the fit; test charge-compatible reversal by matching opposite
   axial coordinates within $2t$, then check the actual projected shifts.
   Average away transverse coordinates and antisymmetrize reversed axial
   pairs if present. Reversal gives `Dinfh`, otherwise `Cinfv`. Test the
   worst site mismatch over rotations and reflected rotations analytically:
   combine absolute axial mismatch and the sum of transverse radii in quadrature.

   **Clarified in implementation, M4 part A (judge decision 2026-12-12):**
   The least-squares rank test is definitive. Only actions proposed at that
   rank compete. Do not search alternative ranks or tilt the fitted line or
   plane to reduce the maximum miss. Within the tolerance band the result
   can therefore depend on the fit. In particular the four unlike sites of
   the thin-cloud test give C1: the fitted plane misses by $1.2t$, even
   though a tilted plane would place every site within t.

2. For rank two or three, choose a spanning tuple maximizing the smallest
   singular value (input order breaks ties). In the zero-noise proof enumerate its
   equal-Gram images, extend the map both ways on a plane and check every
   site. This suffices by [distance reconstruction](../derivations/symmetry/point-groups.md#sym-eq-101).
   At any positive resolution enumerate charge-compatible images, pruning assigned
   pairs **only above** $4t+2b$ in absolute distance change. Two endpoints
   can move t on each side. To extend a tuple, predict remaining sites by
   its linear map: if $Y_A=Y_{\rm tuple}v+w$, a valid image is within
   $2t(1+\|v\|_1)+\|w\|_2$ of the image tuple times v by the triangle
   inequality. Add evaluation and solve residual guards (use the actual
   remainder w); retain all possible targets if ill-conditioned. Match
   uniquely where possible, branching over unused targets only on ties or
   multiple candidates. Check all pairs. Worst-case search can still be
   factorial. **These candidates are not a group.**
3. For each remaining permutation fit an orthogonal map by SVD to minimize
   summed squared site errors. Test actual maximum site residual against
   $2t$ before requiring closure. A least-squares maximum above threshold
   alone need not exclude another orientation. **Clarified in implementation, M4 part A:**
   test both weakest polar completions as witnesses because the covariance
   squares the thin scale. Never prune on their measured RMS. Use the
   [stacked-coordinate tail bound](../derivations/symmetry/point-groups.md#bounds-and-direct-fits-for-part-a)
   above $2t+b$ with an extra SVD backward-error margin. Otherwise, if the
   maximum does not clearly pass, bound feasibility over both determinant signs by subdividing rotation
   angle boxes (three Euler angles covering all rotations plus a fixed
   reflection). The sum of angular half-widths times L bounds motion from
   the box center; discard boxes whose lower bound exceeds $2t+b$, accept
   a witnessed maximum below $2t-b$, otherwise bisect the widest interval.
   Stop unresolved if further refinement is below arithmetic resolution or
   resources are exhausted. Include arithmetic guards on bounds. A failed
   candidate is not a precision failure. Borderline distance matches alone
   neither force inclusion nor veto a resolved site rejection.
4. Require the surviving permutations to close exactly under product and
   inverse. Independently fitted matrices need not multiply. Average the
   projector onto the fitted coordinate row space over these permutations,
   require a separated leading space of the chosen rank, then fit **one**
   shared frame by the full-column-rank thin SVD in the [lift](../derivations/symmetry/point-groups.md#sym-eq-102).
   Include both normal signs in a plane. Index by permutation and, there,
   multiplicative normal sign. Check distinct lifts, orthogonality and all
   products. Generate by adjoining the first missing operation until complete.
5. Apply [fixed-action projection](../formulation/symmetry/point-groups.md#sym-eq-002).
   Require maximum shift below t, every input mismatch below $2t$ for the
   **shared** action (including both planar lifts), unchanged
   charges and counts, no collisions. Check centroid, fixed points and
   idempotence at arithmetic accuracy. Redetect once with the same t without
   recursion; require unchanged rank, site maps and action to rounding.
   If several proposed actions survive, test the group generated by their
   union against the same conditions. Reject unresolved conflicts, changes
   on redetection or nonclosure; do not pick a convenient subgroup.

<a id="requested-geometry"></a>
### Requested geometry (owner decision 2026-12-12)

An optional `symmetry.point_group` string requests **invariance**, not an
exact stabilizer and not a subgroup of the input. Use the names in A (`S2`
is `Ci`). Project even far outside the detection tolerance. Report
`requested_group` alongside the full `detected_group` of the result, and
`displacements` as a bohr quantity of shape `[3,site_count]` (output minus
input), as well as the maximum. The projected result, not a second projection
onto accidental higher symmetry, is the working geometry. `subgroup` still
selects a working subgroup of the detected parent. The same geometry policy
applies later to enabled SCF; a disabled calculation cannot request a group.

**Clarified in implementation, M4 part A (judge, 2026-12-13):** First run
ordinary detection with the input distance override, if supplied. If the
parent contains the requested action, return exactly its ordinary projection,
frame and group, recording `requested_group`. Check closed subsets of the
actual matrix and site action, or the continuous embedding with the required
axial map. This supersedes the arithmetic zero-witness test. If detection is
unresolved, fails or lacks the embedding, use the realization rules below.

**Clarified in implementation, M4 part A (judge decision 2026-12-12):**
Compare fixed-action [projections](../formulation/symmetry/point-groups.md#sym-eq-002)
by total squared displacement, taking the least among fitted candidates
passing separation. Do not seek a global infimum or perturb a collapsed
projection to force distinct sites. Report incompatible assignments at
`symmetry.point_group`, or name the offending zero-based atoms when no
projection passes. For post-projection detection use arithmetic resolution
(eight times b, recomputed on the result), not the user's input uncertainty;
require separation above four times that distance plus b. Echo but do not
apply an override to the post-projection search. Arithmetic failures remain errors.

**Clarified in implementation, M4 part A:** Apply the same indexed separation
check to C1. The $8b$ search only proposes a stabilizer. Check the winning
embedding and containment, and certify all proposed operations on the actual
returned coordinates at the fixed-site gate. On a resolved line remove a
failing reversal (the only possible extension). If higher symmetry cannot
be certified, return just the verified requested action with a diagnostic
`higher_symmetry_unresolved`, not a second projection. Subgroups then use
only that certified parent.

**Clarified in implementation, M4 part A:** Generate standard matrices by
closure of defining turns and reflections. Enumerate same-charge orbits by
stabilizer: a point is generic, on a single mirror, on a rotation axis
(including intersections of mirrors), or at the center. Each orbit is the
left action on cosets of its stabilizer. Assign these to unused atoms in
input order; prune when a pair-distance or radius discrepancy already
bounds the squared cost above the incumbent. Linear requests use axial
projection and optional inversion pairing; when n exceeds the site count
only axial sites are possible.

**Clarified in implementation, M4 part A:** Use the [direct fits](../derivations/symmetry/point-groups.md#bounds-and-direct-fits-for-part-a)
for axial assignments, mirrors, half turns and single square orbits.
**Clarified in implementation, M4 part A (round 2):** For involutions minimize the unsquared stacked
residual by SVD. Count a swapped pair once with weight $\sqrt{2}$ and
omit identically zero fixed-site blocks. Defer guarded spectral gaps until the final cost is known;
subtract the singular allowance before squaring a lower bound (for a line
the tail alone suffices). Use the actual four-cycle and allow a singleton
at the center; keep free height coupled when its input offset matters.
For one tetrahedral or octahedral vertex orbit, possibly with a center,
transport the stabilizer axis and fit the scaled template by unrestricted
orthogonal Procrustes. Test collapse by the common separation rule. Complete
rank-one polar frames perpendicular to the retained direction using a free
lab axis; a zero scale collapses. For a tied spectral optimum project lab
axes into the extremal space, orthonormalize in order and take the first
separated moment-curve direction at positive integers through one more than
twice the pair count. This avoids exact avoidable collisions; it does not
optimize clearance in a finite guard band. Use the spectral cluster rule
below.

**Clarified in implementation, M4 part A (round 3):** Inspect all powers
for a proper principal turn fixing every site and solve that assignment
as a line. For orbits with at most one free seed direction, try the frame
of the largest noncentral orbit. Accept the simultaneous optimum if its
fixed-action projection reproduces every independently fitted orbit within
$a_3$ in radius units. Otherwise retain the coupled search and its stall
veto.

**Clarified in implementation, M4 part A (round 4):** Forced realization
chooses the least squared displacement among the separated candidates it
generates by closed-form fits and then, for coupled frames, multistart.
Submit each candidate direction, including a nonzero least singular fit,
with its measured projection cost. A spectral cluster does not establish a
cost tie. Use lab completion only for an arithmetic tie of measured costs
or a collision. A separated residual norm at most $b/B$ in radius units
attains the zero lower bound to centering accuracy. Keep competitive gap
ambiguities explicit unless zero is certified. Refuse if distinct finalists
cannot be ordered by cost and the arithmetic tie key below.

For a C2v triple with one exchanged pair, try the [direct mirror frame](../derivations/symmetry/point-groups.md#bounds-and-direct-fits-for-part-a)
from the pair difference and the transverse midpoint offset. Check both
reflections against their assigned maps and require a separated zero fit
before dispensing with iteration for that assignment. For coupled frames
only, alternate fixed-action projection in group coordinates with a proper
orthogonal least-squares alignment back to the input (the trace argument
of the lift, flipping the least singular direction if needed). Start with
lab and data frames and cyclic axis choices. Retain stationary fits, not
intermediate iterates. This finite multistart fit is not a global guarantee.
Finish enumeration after a stalled start; report unresolved unless its
assignment's pair/radius lower bound exceeds the winning cost with guard.
Use the normalized centering factor $b/B$ for the maximum site change at
convergence and add $a_3\sqrt{N_{\mathrm{nuc}}}$ to the winning residual
norm when deciding whether a deferred bound can compete.
**Clarified in implementation, M4 part A (round 2):** Form the final minimum
cost class before comparing keys. Coalesce descriptions only when maps match,
whole matrices (including any line projector) agree within the q=3 gate and
projected positions agree at arithmetic scale. Only for distinct competitors
compare sorted matrix lists in laboratory z,x,y
order (no detected parent yet), including the axis projector for continuous
lines, then target lists. Use the subgroup entry cluster rule and arithmetic ties at the cost scale
(with a squared roundoff floor for exact fits). As in ordinary detection,
resource exhaustion is an unresolved result, not evidence of impossibility.

<a id="arithmetic-gates"></a>
### Arithmetic gates (proposed, subject to calibration)

Use $a_q=32qe/(1-qe)$ for q-term work; reject $qe\ge1$, $a_q\ge1/4$,
nonfinite or vacuous tests. The factor 32 budgets several transforms and
solver backward error; it is not a theorem. Record q, scales, gaps and
measured defects. These are not SCF stopping tolerances.

- Product defects: Frobenius norm at most $a_q$ times the product of operand
  Frobenius norms, q the contracted length. Add budgets for sums including
  $a_q$ times the sum of term norms for q summands. Check orthogonality and
  multiplication also against identity/action scale (spectral norm one,
  q matrix dimension). For projected site identities use Euclidean norm,
  $b+a_q L$, q largest of 3, site count and number of averaged terms.
- For spectral, symmetry and eigenpair residuals use spectral norm and
  $a_q$ times the parent operator norm, q the largest ambient dimension
  including doubling. Keep unit scale for permutations, normalized class
  averages, their parts, projectors and compressed right actions. Scale SVD
  by largest singular value; require full rank where inverted. A zero
  parent must give zero, no normalization or artificial split. Cluster gaps
  up to twice the allowance, require total cluster width within twice and
  separation above four times; reject intermediate gaps or chains. For
  character sorting and integer recovery use q group order, absolute scale
  one for normalized entries and indicators, dimension for raw traces and
  recovered degrees; require a unique integer within budget. Apply the same
  unit-scale gap rule to projected seed norms, with known rank as a check.
- For leakage use the [S norm](../formulation/symmetry/point-groups.md#sym-eq-009)
  of the residual via overlap square-root factors, bound $a_q\sqrt{K_{\rm r}}$
  with $q=\max(K,K_{\rm r})$; also check compressed orthogonality at unit
  scale. For continuous actions test Fourier coefficients or atomic generators
  (generator scale $\max(1,\ell_{\max})$). For forbidden Fock entries, row
  differences and paired structure use spectral defects relative to the
  full retained operator, q retained dimension, before any averaging.
  Projector and energy comparisons are specified in C below.

### Names and axes

Count distinct proper axes by their **maximum** order, using all powers.
One axis of order n gives `Cn`; n transverse twofolds plus the principal
axis at group order 2n give `Dn` (three twofolds for `D2`). Counts of
axes of orders (2,3,4,5) must be (3,4,0,0), (6,4,3,0), (15,10,0,6) for
`T`, `O`, `I` of orders 12, 24, 60. Check the [classification argument](../derivations/symmetry/point-groups.md)
and generate the full negative half from one improper operation if present.
No order cap.

- Trivial proper part: `C1`, `Cs` or `Ci` by absence, mirror or inversion.
  Cyclic: horizontal mirror gives `Cnh`, vertical mirrors `Cnv`, otherwise
  `S2n` (half a principal step with z reversed).
- Dihedral: horizontal mirror gives `Dnh`, otherwise `Dnd`. For `D2` try
  all three axes and require the implied generators; the improper fourfold
  distinguishes the axis in `D2d`.
- T with inversion gives `Th`, otherwise `Td` if extended. Extended O and I
  give `Oh`, `Ih`. Without negative elements keep the proper name.

Report right-handed frame columns in input coordinates. Choose z on a
principal axis of highest compatible proper order (mirror normal for Cs),
x on a transverse twofold if available, otherwise in a vertical plane when
present. Order equivalent lines by decreasing absolute projections on
centered atoms in input order then laboratory axes. Orient by the first
resolved positive projection; break remaining ties by signed Cartesian
components. For free axes project the first usable centered atom then lab
x, y, z into the available space. On a line take the first resolved lab
projection perpendicular to z for x, never enumerate continuous twofolds.
Normalize, set y by cross product. Atom: identity. Use the unit-scale gate
with q=3 on normalized directions and sites divided by L, advancing to the
next key on ties. The frame is a convention, not a rotation of the input.

<a id="selecting-a-subgroup"></a>
### Selecting a subgroup

Owner requirement: permit a specific subgroup and automatically descend on
partial aufbau filling. A subgroup of D2h consists of simultaneous sign
changes in some orthogonal frame. For finite groups enumerate closed subsets
generated by up to three commuting nonidentity involutions (operations that
square to identity), including the empty generating set. This covers all:
there are at most three independent signs. For O(3), `Dinfh` and `Cinfv`
use respectively all frame signs, all frame signs and signs fixing z,
including their subgroups. These reach the maxima 8, 8 and 4; on a line
any other maximal choice just rotates the transverse axes.

Choose largest order first. For ties express every matrix in the reported
parent frame (z, x, y order for comparison), sort flattened row-major
entries lexicographically within each subset, then take the lexicographically
first list. Cluster equal entries by the unit-scale q=3 rule; break remaining
finite ties by sorted operation indices. Emit the actual embedding. Proposed
`symmetry.subgroup` accepts a name from `C1`, `Cs`, `Ci`, `C2`, `C2v`, `C2h`,
`D2`, `D2h` using this tie rule, or an object `{"generators":[1,3]}` of
zero-based parent operation indices for an exact finite embedding (close
under products, require a proper subgroup). Also allow continuous parents
to use indices into their ordered sign operations, identity first then
lexicographic (x,y,z) signs with positive first. Reject unavailable requests.
A requested non-Abelian finite subgroup becomes the parent for any later
aufbau descent; never enlarge a user constraint. **Clarified in implementation, M4 part A:**
rank belongs to geometry, not group type. Retain geometric metadata and
restrict an existing finite list even on a line or atom, preserving the
exclusive-or product of inherited sign masks. **Clarified in implementation, M4 part A (round 2):**
`PointGroup::continuous` selects analytic rules; false requires a nonempty
operation list and matching in-range product table before either traversal.
**Clarified in implementation, M4 part A (round 3):** Require the identity
site map at index zero and a bijection for every operation. For finite
fallback recompute the arithmetic span independently of the rejected parent.
A kernel mirror supplies the plane normal directly; order lifts by action on
that normal, not determinant, before generating indices. A proper turn in
the kernel forces a line: retain distinct model indices and products there. Use the same selection in
standalone discovery. No descent on geometry, basis or rank failures.

## B. Computed species and AOs (proposed)

Two p shells on the C3v axis give two axial scalars and two transverse
planes. A **row** is x or y in a plane; a **copy** distinguishes shells.
A symmetric Fock mixes shells the same way for x and y. A **species** is
a distinct irreducible action (no smaller nonzero space is preserved by
all operations), not an orbital. Operations form a **class** if a change
of axes by another group operation takes one into the other. The **character**
is the trace of the action matrix, constant within each class.
The [derivation](../derivations/symmetry/point-groups.md#sym-eq-103) explains
why character projection finds all copies and why row transfer needs matrices.

1. Order operations identity first, then lexicographic target lists with
   positive normal sign first. Conjugate the first unused operation by all
   operations for the next class. On vectors indexed by operations, average
   left multiplication permutations in each class and restrict to normalized
   class indicators (one unit vector per class, constant there and zero
   elsewhere). This is [Burnside class multiplication](../references/bibliography.md#dixon-1967),
   Dixon pp. 446–447 (1)–(2), with class-size normalization, not the modular
   method pp. 447–449 (3)–(9). For Ih solve in dimension 10 rather than 120;
   no reduction for Abelian groups. Group orders are unbounded: `D31h` has 124 elements.
2. Split common eigenspaces in class order. Self-inverse classes give real
   symmetric matrices; for inverse pairs retain both cosine and sine parts
   [of the class average](../derivations/symmetry/point-groups.md#sym-eq-104),
   using the doubled solve as needed. Never pass a raw nonsymmetric product
   matrix to a symmetric solver. Require one complex column per final set of
   eigenvalues. Recover integer dimensions and characters by [weighted normalization](../derivations/symmetry/point-groups.md#sym-eq-104).
3. Test the mean character on squared operations. Zero: pair the distinct
   conjugate scalar rows; their characters are their matrices. Plus one:
   project the real regular action (left permutations) by the character,
   check rank $d_t^2$, then restrict the half-sum of each right multiplication
   permutation and its transpose to the current range in operation order. On a split take the lowest eigenspace
   and restart the scan until dimension $d_t$. Restrict left permutations
   as in [the one-copy construction](../derivations/symmetry/point-groups.md#sym-eq-105).
   Reject minus one, stalled splits, inconsistent dimensions or failed
   products, traces or orthogonality. No tables or complex right splits.

Project coordinate seeds into each selected space, twice orthogonalize,
take largest remaining norm (first index on ties), normalize and make the
first largest component positive real by phase. Use spaces, not arbitrary
solver vectors. Sort complex species by dimension then character signature
(real then imaginary per class, clustering equal components first). Reject
unresolved distinct rows. Name `R<dimension>.<ordinal>` with one-based
ordinal within dimension. Merge conjugates in ascending order as `E(R1.i,R1.j)`
using the first for [conversion to a real plane](../formulation/symmetry/point-groups.md#sym-eq-005).
Order real species by first constituent. Linear labels in increasing frequency:
`sigma+`, `pi`, `delta`, `phi`, `m4`, etc.; insert parity g before u with
underscore before any sign (`sigma_g+`, `pi_u`); sigma plus precedes minus.
Atomic `l0`, `l1`, etc. in ascending degree imply natural parity.

Require one computed M2 kind (default spherical, reject `both`, do not use
BSE `function_type`). Match shell multisets per working-group orbit by kind,
degree, ordered exponents and coefficients at active precision; pair duplicates
by occurrence. Expand Cartesian powers in descending x then y order. Solve the
full-column harmonic system by QR and check residual; transpose alone is not
an inverse. Use descending m (spherical p is x,z,y). Check retained closure
without changing rank. Project retained seeds onto row one, [transfer](../formulation/symmetry/point-groups.md#sym-eq-007)
all other rows and check multiplicities by the retained character inner product.

On a line expand in $x+\mathrm i y$, $x-\mathrm i y$, z in the reporting
frame. Extract frequencies by power difference, average rotations and
reflected rotations and separate inversion parity if present. Rotate back.
This integrates the continuous action, not a finite subgroup. For atoms use
[M2 harmonics with radial powers](../derivations/symmetry/point-groups.md#sym-eq-108),
including traces from higher Cartesian degrees. Check infinitesimal rotations
about two independent axes and inversion. Project columns with $X^TS$, select
independent first-row combinations **in retained coordinates**, repeat on
every row. No radial cutoff. Require total retained rank and metric identity.

<a id="clarified-in-implementation-m4-part-b"></a>
### Clarified in implementation, M4 part B

- **A/B/C handover (review round 1).** In symmetry mode alone, start from
  M3's retained columns on A's working geometry. Before projection form
  $E=X^T S X-I$ and replace $X$ by $X(I-E/2)$. For symmetric E the new
  defect in exact arithmetic is $-3E^2/4+E^3/4$; the factor is invertible
  for small E. This corrects normalization within the same span, without
  changing eigenvalues, cutoff or rank. Even an initially passing metric
  can fail compressed orthogonality (identity gives $(I+E)^2$). Take one
  step and try a second if the defect exceeds half the B gate, keeping the
  better corrected metric. Recheck all B gates; report rank, defect and
  gate on numerical metric failure. `Adaptation::frame` is the resulting X;
  `coefficients` equals `frame` times `retained`. C must use that frame for
  every transform, history and restart check. On descent pass it unchanged.
  Off bypasses B. **Changed on 2026-12-26** ([metric step](#metric-step)): M3 itself corrects
  the columns, with an accurate product and also with symmetry off, and B no longer changes X.
- Check species and member label uniqueness separately, member extents and
  scalar pair conjugacy (the same order budget as catalogue pairing).
  This catches accidental damage, not arbitrary mismatched inputs; do not
  reconstruct geometric actions or recertify every model at this boundary.
- Validate the ordered A class partition against conjugation. Work on real
  class space when every class is inverse-stable, otherwise on its real
  doubling. A final two-real-dimensional complex line needs just one seed
  and its quarter turn. Evaluate joint eigenvalues by Rayleigh quotients.
  Use clustered normalized signatures within degree. Reject unresolved
  gaps; choose the first index within the tie band of a largest seed or
  phase component (tie width twice the unit allowance). Test the largest
  remaining norm against zero with the two/four allowance guard, not a
  radial cutoff. Use balanced sums for long dot products that determine
  small matrices. For matrix identities use the Frobenius upper bound on
  spectral defects, as in A. For the retained trace multiplicity use rank
  scale and the larger of group order and AO count for the sum budget;
  reject vacuous integer tests.
- Use the M2 real harmonics times radial powers also as polynomial coordinates
  on a line. In the M2 sum the even/odd k terms are the real/imaginary
  parts of the transverse plus power; each transverse squared radius adds
  one plus and one minus factor. Thus the signed m columns give the cosine
  and sine pair directly. The axis rotation fixes each shell. Extract dual
  rows by full-rank QR once per degree for the chosen kind, with rank and
  residual guards local to that block. Fill only diagonal shell blocks of
  each unit before applying inversion and retained compression. Integrating
  rotations and reflections keeps exactly the corresponding matrix units;
  average separately with central inversion. Check leakage on these units
  (Fourier coefficients), and on two generators and inversion for atoms.
  For atomic seeds apply each first-row elimination and scaling to all rows.
  Build the leakage factor from S with all positive eigenvalues, including
  those below cutoff. An inadmissible negative eigenvalue is an error;
  only nonpositive roundoff modes get zero weight. At full rank a leakage
  failure indicates lost accuracy, not a nonclosed cutoff.
- Use `species: {"rule":"axial_frequency"}` or the corresponding
  `harmonic_degree` object for continuous groups even with a basis. List
  only populated continuous blocks; retain zero-copy finite blocks. Shell
  maps for continuous actions are identity followed by reversal if present.
  Keep signatures and matrices inline as group metadata. Apply `inline_limit`
  to the adapted coefficient array. Only basis jobs accept an overlap cutoff.

<a id="c-scf-contract"></a>
## C. SCF contract

Use full M2 integrals and [M3 AO contractions](scf.md#eigenproblems-and-overlap).
Transform one-body operators and Focks, not the four-index tensor. Compare
[Dupuis and King](../references/bibliography.md#dupuis-king-1977), pp. 618–619
(23), (26)–(31), p. 620 (41)–(45), p. 621 (51)–(57): they average a
transpose-symmetrized weighted skeleton from a reduced integral list. Here
check defects before averaging aligned equivalent blocks for diagonalization
only. Solve one symmetric copy matrix per ordinary species and one coupled
Hermitian problem per [conjugate pair](../derivations/symmetry/point-groups.md#sym-eq-110).
Lift all partners together. Keep full physical commutators, both triangles,
row weights and UHF spins in fixed X. DIIS linear combinations preserve
symmetry. Never compute residuals from a group-averaged Fock. Keep M3
thresholds, ROHF coupling and stopping rules.

### Filling and descent

Aufbau means filling from lowest energy upwards. At core and every trial
merge copies by increasing energy, separately for each UHF spin. A tie includes levels within $2a_q\|H\|_2$ hartree of its **lowest**
member, q twice retained rank, H the entire retained operator for that solve,
not each species separately. Zero H ties all levels; a tiny nonzero scalar
and zero use the same scale. Fixed counts suppress only inter-species ordering.
Within a tie order copies by catalogue then seed; choose the lexicographically
first feasible sequence of whole-copy assignments (closed before open before
virtual for ROHF, occupied before empty otherwise), warning on alternatives.
Solve ROHF boundaries jointly for beta closed and alpha closed plus open,
not by a greedy beta choice. RHF occupations agree across spins. Never skip
a separated lower level within the applicable ordering.

If no whole-copy assignment exists at an aufbau boundary, owner policy
requires [subgroup selection](#selecting-a-subgroup), not fractional filling
or failure. Record stage, step, spin, offending species and remaining count;
process tied groups in energy order within each solve, alpha before beta
for independent UHF solves. For a failed tie report the first copy that
would be split by filling its rows in catalogue and seed order (for ROHF
check the closed boundary first, then the total occupied boundary). This
ordering diagnoses failure only after testing **all** whole-copy choices.
Re-adapt
from the same S and X, diagonalize the **same** trial operator in the new
blocks and refill both spins; keep the accepted determinant and M3 history
in X (previous entries also obey the subgroup). Stay there for the run.
OH with three pi electrons can thus use `C2v`; atomic B or C with partial
2p uses `D2h`. Every species now has one row. Explicit split counts instead
fail, suggesting subgroup selection or off. Recanonicalize within occupation
class and species only, emitting M3 class order then energy, catalogue, copy,
row. Partner directions need not be unique across numerical contexts.

<a id="input-and-catalogue-discovery"></a>
### Input and catalogue discovery

**Clarified in implementation, M4 part A:** The standalone executable
used input 2 and output 3 before their common activation in C. It accepts `symmetry.point_group` as
above. Euler feasibility stops unresolved after 100000 boxes per permutation.

Standalone `mahoqc-symmetry` takes common system, numerics and output options,
optional `symmetry.point_group` and optional `symmetry.subgroup`.
Optional M2 basis input starts in B. Reject method, SCF controls,
`enabled` and `occupations`; here symmetry is always applied. Without a basis
report A and the abstract B catalogue (continuous rules, not infinite lists).
With a basis allow `overlap_eigenvalue` and report adaptation. Example:

```json
{
  "schema":{"name":"mahoqc-input","version":2},
  "system":{"geometry":{"file":"h2.xyz"},"charge":0,"multiplicity":1},
  "numerics":{"scalar_type":"binary64"}
}
```

SCF requires [M3 basis and method](scf.md#input-document). Top-level
`symmetry` is optional. Its Boolean `enabled` defaults to true by owner
decision; the other optional members are `point_group` (see the
[projection rules](#requested-geometry)), `subgroup` and `occupations`.
All three are forbidden when `enabled` is false.
For minimal H2 the value of `symmetry` could be:

```json
{"enabled":true,"occupations":[{"species":"sigma_g+","alpha":1,"beta":1}]}
```

Absent `occupations` means aufbau. Otherwise supply all nonzero allocations. Omitted
species mean zero; require known unique real species, both nonnegative
integer counts, [whole-copy capacities and totals](../formulation/symmetry/point-groups.md#sym-eq-012),
RHF equality and ROHF nesting.
Use this array of objects for **species** counts everywhere, including echo,
results and restart (not M3's per-column integer lists). Labels are values,
never JSON keys or side-car names. Accept arbitrary input order; serialize
in catalogue order, omitting zero-zero entries. Validate before sorting:
repeat or unknown at `symmetry.occupations[i].species`, illegal count at
`symmetry.occupations[i].alpha` or `.beta`, totals at `symmetry.occupations`.
Indices are zero-based. Echo original ordered geometry, defaults and override;
report actual thresholds separately.

Bind counts to the standalone catalogue for the **same ordered geometry**,
basis, precision, resolution and subgroup. For example, for C2v water find
the all-ones character in `species` (last in ascending signature order,
`R1.4`), check `copies` in `blocks`, and use `{"species":"R1.4","alpha":3,"beta":3}`
alongside the two singly occupied-per-spin species for a minimal RHF basis.
These are local ordinals, not Mulliken names. In a nonplanar C2v example
with one pair of sites in each mirror plane, putting the other pair first
can reverse the order of the two mirror permutations and exchange labels
of equal capacity. Regenerate allocations: a stale but valid label cannot
be detected from the array alone.

<a id="output"></a>
### Output

Follow [common quantities](input-output-schema.md) and [side-cars](side-car-format.md).
All indices zero-based except printed label ordinals. First index varies
fastest. Group data are inline metadata. In the **top-level** `thresholds`
record, `symmetry_distance` and `symmetry_arithmetic` are effective t and b
in bohr, null for an atom or if unavailable. Preserve any user override in
the echo even when the test is inapplicable. Both applications return
`results.symmetry` with these members in order where applicable:

- `detected_group`, `requested_group` (only for `point_group`),
  `higher_symmetry_unresolved` (diagnostic string only on fallback), `enabled` (use projected geometry, always true standalone),
  `geometry_used` (`original` or `symmetrized`), `center` bohr quantity `[3]`,
  `axes` dimensionless `[3,3]` frame columns, `symmetrized_geometry` inline
  M1 bohr geometry in original order, `displacements` bohr `[3,site_count]`,
  `max_displacement` bohr scalar.
- `detected` describes the parent. Finite: `operations` in B order, each with
  dimensionless `[3,3]` `matrix` in input axes and inline integer `permutation`
  of length site count (target per source), `generators` list of operation
  indices, `classes` list of sorted member index lists in class order. Linear:
  `continuous` is `axial`, with `axis` and `mirror_normal` dimensionless `[3]`
  (z and y), `reversal` target list or null. Atom: `continuous` is `orthogonal`
  about `center`. Both continuous cases imply the ordered sign list above.
- `working_group` and `working` give the name and same descriptor for the
  actual calculation, including class-to-operation mapping in SCF. For a
  finite subgroup of a continuous parent use the parent sign-list order
  restricted to that subgroup rather than sorting identical site maps.
  For a plane use the parent's fixed normal for sign ordering. Use null
  for both off. `selection` is `full` for the entire certified parent even
  after a geometry request, `requested` for explicit subgroup selection,
  or (C only) `partial_aufbau` or `off`.
  On descent add `descent` with `from_group`, `to_group`, `stage` (`core` or
  `trial`), `step` (0 for core, otherwise outgoing iteration), `spin`,
  `species`, `remaining` and `reason` (`partial_multiplet`). Include
  `source_catalogue` with the pre-descent descriptor and signatures or rule
  so that the obstructed label is interpreted in its original group.
- Enabled B: `species` is an ordered list of `species` label, `dimension`
  (real rows), `members`. Each finite member has `label`, `degree` d,
  `characters` dimensionless complex quantity `[class_count]`, and standalone
  also `matrices` `[d,d,order]` in operation order. Use `complex:true` and
  real/imaginary pairs even for a real model. One member for real types;
  a merged plane lists **both** degree-one members and signatures, not a
  fictitious complex degree-two row. Continuous cases use `rule` instead of
  a finite list, `axial_frequency` or `harmonic_degree`, with [generator conventions](../formulation/symmetry/point-groups.md#sym-eq-008).
- With adaptation add `blocks` in real catalogue order (`species`, `dimension`,
  `copies`, `offset` into columns; row then copy, copy fastest), including
  continuous labels present. Give `copy` a consecutive index within each
  species in each output orbital set, shared by all rows of that copy.
  Standalone adds real dimensionless
  `adapted_coefficients` `[ao_count,retained_count]`, inline up to `inline_limit`,
  otherwise a side-car of that quantity name. Report `results.basis` and
  `results.orthogonalization` as in [M3](scf.md#output-document-proposed-field-choices),
  identifying AO rows, cutoff and retained rank.
- SCF adds `constrained` (enabled nontrivial working group), `occupations`
  (actual species counts or null off). Add `labels` inside each
  `results.orbitals` block parallel to columns (`species`, `copy`, `row`; null list off). Warn that
  constrained runs exclude spatially broken branches and do not test stability;
  warn on descent. Off skips B and reports A when possible. On detection
  failure emit only `detected_group:"undetermined"`, off usage and selection,
  null working fields and counts, `constrained:false`, plus diagnostic warning.

Complete illustrative standalone output for one He atom without a basis
(binary64, illustrative build and timing metadata):

```json
{
  "schema":{"name":"mahoqc-output","version":3},"status":"success",
  "provenance":{"program":"mahoqc-symmetry","version":"unknown-m008-dev","source_revision":"unknown",
    "compiler":"example","libraries":{"c_library":"example","blas_lapack":"example"},
    "processor":"example","scalar_type":{"name":"binary64","precision_bits":53,"rounding":"nearest_even"},
    "constants_set":"CODATA2022","data_files":[],"threads":{"linear_algebra":1}},
  "input":{"schema":{"name":"mahoqc-input","version":2},
    "system":{"geometry":{"unit":"bohr","atoms":[{"element":"He","position":[0,0,0]}]},"charge":0,"multiplicity":1},
    "numerics":{"scalar_type":"binary64","threads":1,"thresholds":{}},
    "output":{"directory":".","prefix":"he","inline_limit":1024}},
  "thresholds":{"symmetry_distance":null,"symmetry_arithmetic":null},
  "results":{"symmetry":{"detected_group":"O(3)","enabled":true,"geometry_used":"symmetrized",
    "center":{"unit":"bohr","shape":[3],"values":[0e0,0e0,0e0]},
    "axes":{"unit":"dimensionless","shape":[3,3],"values":[1e0,0e0,0e0,0e0,1e0,0e0,0e0,0e0,1e0]},
    "symmetrized_geometry":{"unit":"bohr","atoms":[{"element":"He","position":[0e0,0e0,0e0]}]},
    "displacements":{"unit":"bohr","shape":[3,1],"values":[0e0,0e0,0e0]},
    "max_displacement":{"value":0e0,"unit":"bohr"},"detected":{"continuous":"orthogonal"},
    "working_group":"O(3)","working":{"continuous":"orthogonal"},"selection":"full",
    "species":{"rule":"harmonic_degree"}}},
  "warnings":[],"run":{"started":"2026-12-12T00:00:00Z","wall_time":{"value":1e-3,"unit":"second"},"data_directory":null}
}
```

<a id="coordinated-migration"></a>
### Coordinated migration

Owner approval 2026-12-12. Change the shared [schema](input-output-schema.md#schema-identification)
and M3 restart contract together: input 1 → 2, output 2 → 3. Accept only
one current version, including file restart. Document the projected working
copy as distinct from the unchanged input. No runtime legacy default.

1. Inventory all milestones' regressions, samples, comparisons, references,
   saved outputs and restart archives. Dispatch by outer schema. Migrate
   standalone input and every embedded input, adding `"symmetry":{"enabled":false}`
   to **every historical SCF input**, including echoes. For an archived
   guess also set `method.guess.record.symmetry` to `{"enabled":false}`;
   a record is not itself a versioned input. Keep relative
   file references and migrate their target archives in place in the same
   operation. Preserve original positions, coefficients, occupations, hashes
   and all numerical data. Non-SCF documents get only applicable schema
   transitions. Never regenerate numbers or edit historical external results.
2. For migrated successful SCF outputs only, `results.symmetry` is exactly
   `{"enabled":false,"selection":"historical_off","geometry_used":"original"}`.
   No invented detection, projection, thresholds or labels. Require matching
   disabled echo; derive off records as for new off files. Preserve error
   envelopes without adding missing results or echoes. A new off run attempts
   detection; bit identity concerns archived data, not a promise about reruns.
3. Extend the [migration check](../../tools/mahoqc_regression/migration.py)
   narrowly. For an outer `mahoqc-output` 2 → 3 verify both outer identities
   and versions and, where an echo exists, both exact schema records at
   `input.schema`: `mahoqc-input` 1 → `mahoqc-input` 2. Only after these
   checks exempt that precise nested `input.schema.version` change from the
   numeric comparison alongside the existing outer transition. Reject missing
   required echoes, wrong identities, unexpected transitions and any other
   number change. Never skip `input` or arbitrary version keys. Check the
   allowed structural additions, bit/text identity of every original datum
   and byte identity of all side-cars under [regression rules](../../regressions/README.md).

<a id="restart-and-failure-paths"></a>
### Restart and failure paths

Keep [M3 archive and checks](scf.md#restart-proposed-field-choices). Derive a
file record from the source **final results**, never its archived guess.
`record.symmetry` always contains `enabled`; off needs nothing else. If on
include t, projected ordered geometry (original atoms already in M3), detected and
working descriptors and frames, selection and any descent, ordered species
signatures or continuous rule, blocks, cutoff, rank, requested subgroup,
requested allocation or aufbau, actual counts and source occupied labels
per orbital block. Match M3 method, spins, basis including inline data and
digest, scalar and precision. Also record `constants_set` from source
provenance for enabled records and require the same constants. Require identical parsed input
symmetry context, use mode and policy; M3 iteration controls may change.
Reconstruct and verify any reported automatic
subgroup and resume in it; replay must not rechoose the parent occupation.
Carry the source descent record forward as such (`inherited:true`), not
as a new core or trial event.
Match discrete maps, dimensions and labels exactly; compare derived geometry
by the projected-site arithmetic gate and matrices/signatures by their
unit/degree gates. Do not match arbitrary eigenvectors or free partner axes.

Verify payload, SHA-256, shape and occupation patterns. Keep M3 occupied-only
metric and retained-span tests (both $8\sqrt e$), closed **and** open together
for ROHF. In X coordinates require complete distinct source row sets per
occupied copy and occupation class. Project each copy onto its declared
species; test leakage by Frobenius norm, and invariance of copy and spin
projectors by Frobenius norm of the commutator with each action (continuous
generator tests as in B). Bound each by $a_q\sqrt{r}$ for projector rank r,
q twice retained rank, with generator scaling as above; empty passes. Check
actual counts and nesting. Apply spin checks also at each accepted step.
Copy and row numbers refer to source columns only, not the new solve order.
Do not repair a guess. Recompute physical quantities and start fresh DIIS.

After envelope and M1 validation check controls and detect before basis
preparation. Preserve M3 error envelopes, I/O and nonconvergence paths, no
partial results. Give detected group in subsequent errors or `undetermined`
with candidate diagnostics. **Disabled SCF proceeds on any detection failure**;
invalid input controls remain errors. Otherwise use `invalid_input` at the
offending key for invalid options, incompatible basis, counts or restart;
at `symmetry.subgroup` for unavailable embedding, `system.geometry` for
conflicting fits (state operations, residuals and resolution), `basis` for
a cutoff whose closure cannot be verified (state cutoff and rank). Arithmetic loss, failed algebra or
eigensolve: `numerical_failure` with null location. Never silently switch off.

### Clarified in implementation, M4 part C

- For enabled solves compensate each direct and exchange sum separately
  (including open exchange), in M3 index order. Subtract the previous
  addition's rounding error from the incoming product; estimate the new
  error by subtracting the old sum then the corrected product from the
  rounded sum. This reduces accumulation over $K^2$ terms before projection:
  an AO error $E$ becomes $X^T E X$, potentially amplified by $\|X\|_2^2$.
  No change to the forbidden-block gate, physical residual or off path.
- Providers must supply a certified B decomposition in the fixed refined
  frame, including on replacement. Check the retained transform's Gram
  defect in Frobenius norm at the B unit gate (q retained rank) before use,
  and the final lifted $C^T S C-I$ at the limit $\tau_X$ of the [metric step](#metric-step) for each orbital set.
- Descent can select a different orientation or SCF branch than an unblocked
  core solve. Compare on/off only on the same branch, using the same starting
  occupied spaces at the same geometry, not merely the same electron counts.
- A file's fresh core event requires a core guess. A fresh trial requires
  a numbered outgoing row with positive vector count and a successor.
  Inheritance requires a restart guess. For archived or inherited events
  the originating history need not be available: require a representable
  successor for every trial, not a bound from the replay history or cap.
  Compare the finite nonnegative maximum displacement as a derived length
  at the same absolute budget as the site shifts, not as an input control.
- `spin` names the boundary: `alpha` for a paired RHF spatial fill,
  `beta` for ROHF closed and `alpha` for ROHF total. The outgoing trial
  number is the history row that generated it. A suffix count capped at two
  distinguishes impossible, unique and ambiguous ties without enumerating
  determinants. A seed is the within-block solve ordinal; on the doubled
  spectrum take independent directions in eigenvalue order, removing both
  accepted partners twice by orthogonalization. Report one common energy.
- `working_axes` gives the convention frame of an enabled working group.
  `descent.source_catalogue` contains `working`, `axes` and `species` for
  the obstructed group. A requested embedding can itself descend, but only
  within that embedding. Off does not emit working axes. A distance override
  remains in the echo even for an atom. Detection failure off has null
  effective limits. An empty allocation is valid for zero electrons.
- Enabled `record.symmetry` starts with the source `results.symmetry` and
  adds `controls` (defaulted symmetry input; absent counts mean aufbau),
  `distance_override` (null if absent), effective `symmetry_distance`,
  `constants_set`, `cutoff`, `retained_count` and `labels` keyed by orbital
  block with occupied entries only. The working action and source catalogue
  are reconstructed; step and boundary are historical metadata checked for
  consistency, not a requirement to repeat the old SCF trajectory. A file
  may itself have inherited the descent. Free orbital row directions are
  checked by range, not coefficient equality. In a linear group use the
  compressed Fourier units from B for projector commutators. Their first
  column suffices: transpose follows from projector symmetry and multiplication
  supplies the other units. The copy frame used to diagonalize the next trial
  does not depend on the source row order.
- The common reader checks the optional symmetry section as an object;
  system and integrals pass it through like `method`. For version migration,
  recognize standalone SCF inputs by method name and SCF outputs by program
  identity. Require a valid echoed method only for success. Preserve malformed
  error fields, descending only into object guesses and records. Error outputs
  without an echo do not gain one.

<a id="metric-step"></a>
### Metric step

Implemented on 2026-12-26, between M9 and M10. Where parts A to C above state another limit for a test
named here, this section applies. "Present limit" is the limit those parts give. Here $\tau_X$ and $\operatorname{cond}_{\mathrm r}$ are those of
[linear algebra](linear-algebra.md#metric-orthonormality), and $a_q$ is the
[arithmetic gate](#arithmetic-gates). $S$ and $F$ are stored with rounding errors and are
invariant only to these. The frame magnifies that by the condition number
([`SYM-EQ-111`](../derivations/symmetry/point-groups.md#sym-eq-111) to
[`SYM-EQ-114`](../derivations/symmetry/point-groups.md#sym-eq-114)), and no correction of $X$ removes it.

**The five tests with the larger of present limit and $e\operatorname{cond}_{\mathrm r}$** (owner decision, 2026-12-26). $n=K_{\mathrm r}$, $|\mathcal G|$ is the
order of the group, "scale" the [generator scale](#arithmetic-gates), one for operations. The new limit is
$\max(a_q,e\operatorname{cond}_{\mathrm r})$ times the factor, which stays.

| Test, code | Defect and norm | $q$ | Factor | Reason |
| --- | --- | --- | --- | --- |
| Orthogonality in $X$, `Builder::compress` in [`adapt.cpp`](../../modules/symmetry/src/adapt.cpp) | $A_g^TA_g-I$; for a generator $A+A^T$; Frobenius | $K$ | 1; scale | [`SYM-EQ-111`](../derivations/symmetry/point-groups.md#sym-eq-111) |
| Partner transfer, `certify` in [`certificate.hpp`](../../modules/symmetry/src/certificate.hpp) | Action on the columns of a species minus its matrix; Frobenius | $\max(K,\lvert\mathcal G\rvert)$ | Root of the number of columns | [`SYM-EQ-114`](../derivations/symmetry/point-groups.md#sym-eq-114) |
| Forbidden blocks, `checked_operator` in [`blocked.hpp`](../../modules/scf/src/blocked.hpp); every Fock matrix and the core operator of a restart | Forbidden part and row differences; spectral | $n$ | Spectral norm of the operator | [`SYM-EQ-113`](../derivations/symmetry/point-groups.md#sym-eq-113) |
| Projectors of the SCF, also of a restart, `check_projector` in the same file | $[A,P]$; Frobenius | $2n$ | $\sqrt r$ times scale, $r$ the number of columns | [`SYM-EQ-114`](../derivations/symmetry/point-groups.md#sym-eq-114) |
| Projectors of [MP2](mp2.md#metric-step), `projector` in [`slices.cpp`](../../modules/posthf/src/slices.cpp) | $[A,P]$; Frobenius | $2n$ | The same | The same |

**The three uses of $\tau_X$** in place of $a_K$, all with the accurate product:

| Use, code | Defect and norm | Factor |
| --- | --- | --- |
| Metric of $X$ and of the adapted coefficients in `adapt`; of the final orbitals in [`scf.cpp`](../../modules/scf/src/scf.cpp), MP2, CI and CC | $C^TSC-I$; Frobenius | 1 |
| Leakage **with all modes retained**, `Builder::compress`: operations, generators and the Fourier units of linear molecules | $TX-XA$; $S$ norm | $\sqrt n$ times scale |
| Reconstruction of the [MP2 slices](mp2.md#metric-step), `reconstruction` in `slices.cpp` | $S$ norm | $\sqrt n$ |

**Unchanged:** the tests of metric and generators over AOs, multiplicities, ranks,
pivots, ties and phases, leakage with dropped modes, the containment of a restart copy in its [species](scf.md#metric-step), and the two tests of the
retained transform $U$ below. Ranks and choices never use a wider limit.

- **Interface.** `adapt` no longer corrects $X$ and loses its argument `FrameMode`. It
  requires a frame corrected by `reduce_overlap`; a rough one is refused. `Adaptation::frame` is that $X$
  unchanged, so descent keeps it. `Adaptation::metric` holds $\tau_X$ and `Adaptation::invariance` holds $e\operatorname{cond}_{\mathrm r}$.
- **Retained transform.** $U$ is orthonormal in the unit metric. `adapt` requires $\lVert U^TU-I\rVert_{\mathrm F}\le a_K$ and `validate_blocks` of the SCF the
  limit $a_n$, which is stricter with dropped modes; both tests stay. If the defect exceeds $a_n/2$, `adapt` first corrects $U$ with `orthonormalize`, $S=I$ and target $a_n/2$.
- **Order in `adapt`.** Limits from the spectrum; metric of $X$; leakage, AO metric and orthogonality of each action; ranks and rows; correction of $U$; then the
  tests of what is returned: species, $U^TU$, and the metric of $XU$. For a finite group the species test is the partner transfer, moved behind the correction. For linear molecules and
  atoms it is **new**: every action leaves the columns of a species in their span, Frobenius norm at most $\max(a_K,e\operatorname{cond}_{\mathrm r})$ times scale and the root of the number of columns, else
  `numerical_failure` "Species closure failure". The AO test comes before the test in $X$ for operations and generators alike, so that
  a fault of $S$ or of the action is named first. The correction of $U$ and the tests after it are one private function, `complete` in
  [`certificate.hpp`](../../modules/symmetry/src/certificate.hpp), so that a test can give it transforms that the steps before do not return.
- **Empirical.** Neither limit is a bound. A beryllium atom with 82 uncontracted functions
  (12s8p5d3f, exponents $0.003\cdot1.55^k$ bohr⁻², $k=0,1,\ldots$ in each shell type,
  $\operatorname{cond}_{\mathrm r}=1.8\cdot10^7$) had a forbidden block of
  $1.7e\operatorname{cond}_{\mathrm r}$. It stays refused, and this is accepted.
- **Price.** A wider limit accepts larger faults of $S$, $F$ or an action. The
  [verification](../verification/symmetry.md#metric-faults) measures how much larger.
- **Correct runs that are refused.** Besides that atom these are symmetric chains of four H atoms with one very diffuse function each and condition numbers above $5\cdot10^4$
  ([measurement](../verification/scf.md#metric-measured)): the first Fock matrix or a later trial operator has forbidden blocks above the limit. The large density there magnifies the rounding errors of the integrals and of the sums in $F$; the record says what was separated and what was not.
  Such an operator is refused, not projected. With a dropped mode the leakage can refuse them, too. It cannot tell a cut through equivalent functions from rounding, and its message names both. Neither limit was changed after this measurement.

Deferred: symmetry-unique integrals, screening, tracking, stability analysis,
ensembles, complex MOs, spin-orbit symmetry, gradients and cross-context
restart. Part D follows the [verification plan](../verification/symmetry.md).

<a id="deferred-open-items"></a>
Closed item (it was open from M5 to the metric step):

- **Retained-metric gate and the conditioning of the retained space**
  (found in M5 part B, [gradients design B12](gradients.md#part-b-clarifications)).
  The retained and adapted metric gates of the SCF adaptation
  ("Invalid retained metric", "Adapted retained metric failure") did not
  scale with the conditioning of the retained overlap space. For four
  collinear H atoms with spacings 0.5, 0.4 and 0.6 bohr and one $s$ function
  of exponent 0.05 each (smallest retained overlap eigenvalue
  $3.3\times10^{-4}$ with the cutoff $10^{-5}$), a default run with symmetry
  enabled failed with `numerical_failure` "Invalid retained metric" in
  binary64 (defect $4.8\times10^{-14}$ against the gate
  $2.8\times10^{-14}$) and binary128, and at full rank as well. A user's default run of an ill-conditioned basis therefore
  failed in M4 to M9. A gate that includes the condition number of the retained
  metric, or a documented error message pointing to the overlap cutoff, is
  a possible remedy. **Decided by the owner and implemented on 2026-12-26:** the limits and the correction of the
  [metric step](#metric-step). This run now succeeds in binary64, binary128 and MPFR(256) with the cutoff $10^{-5}$, and at full rank in MPFR(256);
  at full rank the SCF does not converge in the narrower types ([results](../verification/scf.md#metric-results)). **Closed.**
