# Configuration interaction: the `ci` module, `mahoqc-ci` and the integral-file converter

Status: accepted and normative for milestone M7 (reviewed and judged on
2026-12-19, accepted by the owner on 2026-12-23). Part A (strings, blocks,
replacement tables, spin operators and
projector) is implemented, with the
[clarifications of part A](#clarified-in-implementation-m7-part-a). Part B
implements the [Hamiltonian](#hamiltonian-action); part C adds the
[eigensolvers](#eigensolvers). Part D adds the [orbital partition](#ci-part-d).
Part E adds [full-group labels](#ci-part-e). Part F adds [both executables](#ci-part-f).
Part G adds [regressions](../verification/ci.md#regression-cases),
[samples](../../samples/M000007/README.md) and the
[external comparison](../verification/ci.md#external-ci). The
[owner decisions of 2026-12-19](../notes/ci/m7-ci-notes.md#scope), the
[owner decisions on the review](../notes/ci/m7-ci-notes.md#owner-decisions-on-the-review)
of the same day and the design constraint of 2026-12-17 are binding. The
other choices here were settled in review on 2026-12-19 and are listed in
the [notes](../notes/ci/m7-ci-notes.md#decisions-on-the-open-questions);
see the [part C calibration](../verification/ci.md#part-c-results) for solver
defaults. See also the [angular checks](../verification/ci.md#angular-momentum-checks). The mathematics is in the
[formulation](../formulation/ci/ci.md) and the [derivation](../derivations/ci/ci.md);
this document does not redefine it. See the
[verification record](../verification/ci.md) for evidence.

## Modules and dependencies

- New module and namespace `ci` at [layer 4](architecture.md), next to
  `posthf` (owner decision on the review, 2026-12-19). It depends on `core`,
  `linalg`, `scf`, `symmetry` and `posthf` through public headers only. A
  separate module keeps the CI vectors, string spaces and Hamiltonian action
  available to M8 (reduced density matrices) and M9 (CCSD verified against
  full CI) without the MP2 code. Registered in `architecture.md` in part A,
  which links only `core` and `linalg`; `scf`, `symmetry` and `posthf` join
  with the parts that use them (clarified in implementation (M7 part A)).
  From M8 part B on it also depends on the public headers of `rdm`, for the
  [construction of density matrices](rdm.md) from CI vectors.
- `posthf` gains a small public header `mahoqc/posthf/transform.hpp` with
  `posthf::transform_active(problem, columns, memory_mib)`. It transforms the
  AO repulsion integrals of an `scf::ScfProblem` to the given orthonormal
  columns with the existing M6 rectangular transformation
  ([M6 part A](mp2.md)) and returns one value per element of the unique set
  $\mathcal U$ of [`CI-EQ-108`](../derivations/ci/ci.md#ci-eq-108), in increasing
  compound pair order, together with the measured payload. The class
  `posthf::detail::Transform` in `modules/posthf/src/transform.hpp` stays
  private; the wrapper is the only new entry point, and a test shows that
  the M6 MP2 path is bit-identical before and after the change. It is used
  for the active integrals of [`CI-EQ-003`](../formulation/ci/ci.md#ci-eq-003)
  and later by M9. Like the rest of `posthf` it is `RealScalar` only.
- `linalg` gains a generic real symmetric block Davidson solver that knows
  nothing about chemistry: it receives the operator, the preconditioner,
  an optional projector, a scalar shift and the starting vectors as
  callbacks or values. The dense path uses the existing `symmetric_eigen`.
- `mahoqc-ci` in `apps/ci` drives SCF, integrals and `ci` (owner decision on
  the review, 2026-12-19). The integral-file converter `mahoqc-fcidump` in
  `apps/fcidump` links only `core` and `io`; it reads a `mahoqc-ci` output and
  is outside every module ([architecture](architecture.md), "Executables and
  data").

## Separation of concerns (owner constraint, 2026-12-17)

```text
fresh SCF reference (application)
        ↓
OrbitalPartition: inactive, active, classes, Abelian labels, generators
        ↓
ActiveHamiltonian: E_core, F^I, TwoElectronSource (interface)
        ↓
StringSpace and CiSpace: strings, groups, blocks, vector layout
        ↓                       ↓                       ↓
HamiltonianAction (sigma)   SpinAction (S^2, projector)   OneBodyAction (generators)
        ↓                       ↓                       ↓
linalg eigensolver (Davidson or dense), with ci-supplied callbacks
        ↓
roots: energies, spin, labels, angular momentum, leading determinants
```

The Hamiltonian action never calls the eigensolver, and the eigensolver
never sees integrals, strings or spin. The integral access is an interface:
the conventional four-index array is its only M7 implementation, and nothing
in the action assumes it. The [independent verifier](../verification/ci.md#independent-oracles)
shares none of these components.

## Data types and API

Quantum-chemistry types are templated over the working scalar. Energies,
thresholds and $\langle\hat{\mathcal S}^2\rangle$ are real; see the
[real-only eigensolver carrier](#complex-scalars). M7
instantiates the real scalar types of the [scalar policy](scalar-types.md)
only (binary32, binary64, enabled binary128, MPFR). No bare floating-point
literal appears in templated code; indices are the signed `Index` of
[linalg](linear-algebra.md), storage is column-major.

- `OrbitalPartition`: original MO column of every inactive and active
  orbital, active order, class (closed, open, virtual; one class for CASCI
  and full CI), Abelian label, orbital energy, the M4 level of each orbital
  with its axial frequency $a_{\mathrm l}$ or atomic degree $\ell_{\mathrm l}$,
  the re-adaptation transform of each level and, when the
  [angular-momentum route](../formulation/ci/ci.md#angular-momentum-route)
  applies, the generators $A_k$ of [`CI-EQ-008`](../formulation/ci/ci.md#ci-eq-008)
  as dense $n_{\mathcal A}\times n_{\mathcal A}$ matrices with their axes.
- `ActiveHamiltonian<Scalar>`: `core_energy`, `one_body` ($F^{\mathcal I}$,
  $n_{\mathcal A}\times n_{\mathcal A}$) and a reference to a
  `TwoElectronSource<Scalar>`. The interface offers the dimension, a
  symmetry tag (`real_eightfold` now; a `hermitian_fourfold` tag is reserved),
  `value(p,q,r,s)` and `pair_slice(p,q,out)` filling the $n_{\mathcal A}\times n_{\mathcal A}$
  matrix of $(pq|rs)$ over $(r,s)$. `DenseTwoElectron<Scalar>` stores all
  $n_{\mathcal A}^4$ values, first index fastest, and fills all eight
  positions of every orbit from the one value per element of $\mathcal U$
  returned by `posthf::transform_active`
  ([`CI-EQ-108`](../derivations/ci/ci.md#ci-eq-108)). The eightfold symmetry is
  then exact by construction; differently ordered floating-point sums can
  differ by rounding. **Diagnostic (clarified in implementation (M7 part B)):**
  the [Python verifier](../../tools/reference/ci-oracle.py) sums directly
  from AO data for every ordering. The [C++ test](../../modules/ci/tests/test_hamiltonian.cpp)
  checks the retained representative and its dense copies and slices, not
  discarded rectangle positions. Other representations
  (factorized, fitted, diagonal Gausslet forms in a later project) implement
  the same interface.
- `StringSpace`: for each spin, the strings grouped by **class key** and
  Abelian label. The class key of a string is (closed holes, virtual
  electrons) for truncated models and empty otherwise; a model admits a pair
  of groups by the sums of the keys ([`CI-EQ-004`](../formulation/ci/ci.md#ci-eq-004)).
  `StringSpace` enumerates and ranks **every** string group of the active
  orbitals and electron count, not only the admitted ones: the label-changing
  images of the generators need other groups, and M8 needs any string.
  Inside a group strings are sorted by the colexicographic rank
  $\sum_{j}\binom{p_j-1}{j}$ of their occupied orbitals $p_1<p_2<\cdots$
  (one-based), which is the reverse lexical order of
  [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest), section 11.8.2.
  A string is found by binary search of its rank in its group; ranks are
  checked 64-bit integers and an unrepresentable binomial is `unsupported`.
- `ReplacementTable`: for each string the single replacements of
  [`DET-EQ-002`](../formulation/ci/ci.md#det-eq-002) (target group, target
  index, $p$, $q$, sign) and the same-spin pair replacements of the last
  line of [`DET-EQ-105`](../derivations/ci/ci.md#det-eq-105), restricted to
  strings that occur in an admitted block or in an image block of the
  generators.
- `CiSpace`: the admitted blocks for one label, each a dense column-major
  array with alpha strings as rows; blocks ordered by alpha group, then beta
  group, in group order (class key, then label catalogue order). This fixes
  the coefficient order of every vector. Image spaces are `CiSpace` objects
  of the same model and spin for the image labels.
- Clarified in implementation (M7 part F): the driver holds the partition
  and Hamiltonian and builds a `CiSpace` per target. `ci::solve_block`
  returns an owning `ci::BlockResult<Scalar>` with roots, diagnostics and
  vectors; no duplicate `Problem`/`Result` wrapper. Lower calls are
  public for M8 and tests: `apply_hamiltonian(space, replacements, ham, c, y)`,
  `apply_spin_squared(space, replacements, c, y)`,
  `project_spin(space, replacements, twice_spin, c)` (see
  [the part A clarification](#clarified-in-implementation-m7-part-a)),
  `apply_one_body(space_from, space_to, replacements, A, c, y)`,
  `diagonal(space, replacements, ham)`, `spin_averaged_diagonal(space, replacements, ham)`. `apply_one_body` evaluates
  $y=\hat A(B)c$ for a real matrix $B$ over the active orbitals, with
  $\hat A(B)=\sum_{pq}B_{pq}\hat E_{pq}$ on both spins, from the coefficients of
  `space_from` into those of `space_to`; it refuses spaces of different
  model, spin or electron count.

<a id="clarified-in-implementation-m7-part-a"></a>
### Clarified in implementation (M7 part A)

The headers are [`strings.hpp`](../../modules/ci/include/mahoqc/ci/strings.hpp),
[`space.hpp`](../../modules/ci/include/mahoqc/ci/space.hpp) and
[`spin.hpp`](../../modules/ci/include/mahoqc/ci/spin.hpp). The points below
fix what the list above left open; none changes the mathematics.

- `ActiveOrbitals` holds the part of `OrbitalPartition` that the strings
  need, in active order: the class of every active orbital
  (`OrbitalClass::active` for CASCI and full CI; `closed`, `open`,
  `virtual_orbital` for CIS and CISD), its label code $b(\Gamma_p)$, and the
  codes of all labels of $\mathcal H$ in catalogue order (`label_order`, a
  permutation of $0,\ldots,2^g-1$). Part D builds it from the partition. The
  group order "class key, then label catalogue order" uses the position of
  the label code in `label_order`; with symmetry off every code is 0.
- `StringGroup` gives the global indices of its strings; a string is
  identified by its global index or by (group, index in group).
- A `SingleReplacement` of a source string means
  $\hat E^{\sigma}_{pq}|J_{\sigma}\rangle=\varepsilon|I_{\sigma}\rangle$ with
  $p$ = `created`, $q$ = `annihilated` and target $I_{\sigma}$ given by group
  and index. A `PairReplacement` means
  $a_{p\sigma}^{\dagger}a_{r\sigma}^{\dagger}a_{s\sigma}a_{q\sigma}|J_{\sigma}\rangle=\varepsilon|I_{\sigma}\rangle$
  with $p<r$ created and $q<s$ annihilated; it includes every term of the
  last line of [`DET-EQ-105`](../derivations/ci/ci.md#det-eq-105), also those
  where $\{p,r\}$ and $\{q,s\}$ share orbitals (including $\{p,r\}=\{q,s\}$).
  Entries of a string are in a fixed order (singles by annihilated, then
  created orbital; pairs by the annihilated, then the created pair). A
  `ReplacementTable` is built for a list of groups.
- Because a table is shared by a space and its image spaces, the lower calls
  take the two tables explicitly as `Replacements{alpha, beta}`:
  `apply_spin_squared(space, replacements, c, y)` and
  `project_spin(space, replacements, twice_spin, c)`; spins are passed as
  $2\mathcal S$ (`twice_spin`). `CiSpace::alpha_groups()` and `beta_groups()`
  list the groups a table must cover. The later lower calls
  (`apply_hamiltonian`, `diagonal`, `apply_one_body`) take `Replacements` in
  the same way; the table coverage required by `apply_one_body` is fixed in
  part E.
- `CiSpace(alpha, beta, model, twice_spin, target)` takes the requested spin
  because the CIS sector set depends on whether $\mathcal S=\mathcal S_{\mathrm{ref}}$;
  $2\mathcal S_{\mathrm{ref}}$ is the number of open orbitals, and
  `admitted_levels(model, twice_spin, reference_twice_spin)` returns the
  admitted levels $L$ of [`CI-EQ-004`](../formulation/ci/ci.md#ci-eq-004)
  (empty for CASCI and full CI, which admit every pair). The largest number
  of singly occupied orbitals, which fixes $\Sigma$ of
  [`SPN-EQ-003`](../formulation/ci/ci.md#spn-eq-003), is computed when the
  space is built.
- `count_states(space, twice_spin)` returns the determinant and
  configuration counts and $d_{\mathcal S}$ of
  [`SPN-EQ-002`](../formulation/ci/ci.md#spn-eq-002); each configuration is
  counted once, at its determinant whose alpha open-shell electrons occupy
  the lowest singly occupied orbitals, which lies in the space because every
  space is spin complete. $d_{\mathcal S}$ is zero for $|\mathcal M_S|>\mathcal S$
  or $\mathcal S-\mathcal M_S\notin\mathbb Z$. `multiplet_count(k, twice_spin)`
  is $f(k,\mathcal S)$ of [`SPN-EQ-103`](../derivations/ci/ci.md#spn-eq-103).
- `spin_expectation`, `assigned_spin` and `accepts_spin` evaluate
  [`SPN-EQ-004`](../formulation/ci/ci.md#spn-eq-004); the tolerance is passed
  by the caller (its value $\tau_{\mathcal S^2}$ is calibrated in part C).
  `spin_expectation` returns `Scalar`, which equals `RealOf<Scalar>` for the
  real types instantiated; the return type and a conjugated product follow
  when complex scalars arrive.
- When $2\mathcal S$ exceeds the largest number of open shells the space has
  no spin-$\mathcal S$ state and `project_spin` returns zero (it applies the
  factors of the lower spins up to $\mathcal S$, which include spins outside
  $\Sigma$).
- Errors: a spin and projection with $|\mathcal M_S|>\mathcal S$ or
  $\mathcal S-\mathcal M_S\notin\mathbb Z$ is `invalid_input` at `ci.twice_ms`
  (from `CiSpace` and `project_spin`); a binomial, rank, string storage or
  determinant count beyond the 64-bit index is `unsupported`; malformed
  orbital data, inconsistent string spaces, uncovered tables and a space
  that is not spin complete are `internal_error`.

<a id="clarified-in-implementation-m7-part-b"></a>
### Hamiltonian interfaces (clarified in implementation (M7 part B))

- [`transform_active`](../../modules/posthf/include/mahoqc/posthf/transform.hpp)
  takes an AO-by-active view in active order, uses it for all four slots
  of the M6 rectangle and extracts the canonical entries in each batch.
  Its local MiB allowance covers the returned unique values and concurrent
  rectangles (M6 slot sizes); check the sum at width one before allocating
  either, then report the actual peak in bytes. The calling CI driver in
  part F must also precharge the dense store and tables before constructing
  them (including simultaneous live buffers); these lower constructors
  take no budget. The action borrows the tables and never builds them.
- [`inactive_fock`](../../modules/ci/include/mahoqc/ci/hamiltonian.hpp)
  takes preselected inactive and active coefficient views and the integral
  source, returns the owning one-body matrix (one triangle mirrored after
  projection), core energy and a borrowed source reference. The source must
  outlive all uses. Real energies use `scalar_traits<Scalar>::real_type`.
- Read replacements **from** the output string: their adjoints connect the
  source to the output with the same sign, so annihilated indices of table
  entries are creation indices of the integrals. Include the occupied
  diagonal excitations in both spins, including both factors of the mixed
  term. Input and output vectors must be disjoint. Both diagonal routines
  take the same tables for consistency and validate coverage, but use
  occupations directly. Compute the average only at the representative
  used by `count_states`, then look up that representative to copy the
  value to other assignments without a configuration-sized cache.

<a id="hamiltonian-action"></a>
## Hamiltonian action

`apply_hamiltonian` implements [`DET-EQ-003`](../formulation/ci/ci.md#det-eq-003)
in its normal-ordered same-spin form ([`DET-EQ-105`](../derivations/ci/ci.md#det-eq-105)):

1. Alpha same-spin part: for each target alpha string, its single
   replacements with $F^{\mathcal I}_{pq}$ and its pair replacements with
   $(pq|rs)-(ps|rq)$, each applied to whole rows of the admitted blocks.
2. Beta same-spin part: the same on columns.
3. Opposite-spin part: for each target alpha string and alpha replacement
   $(p,q)$, fetch `pair_slice(p,q)`; for each target beta string and beta
   replacement $(r,s)$ accumulate the product of the two signs, the integral
   and the source coefficient, if the source pair is admitted.

Every output element is accumulated by one owner, in a fixed order of
replacements; this is a design rule for future threading. The Hamiltonian
matrix is formed only on the dense path, by applying the action to unit
vectors. `diagonal` evaluates [`DET-EQ-004`](../formulation/ci/ci.md#det-eq-004);
`spin_averaged_diagonal` evaluates [`DAV-EQ-003`](../formulation/ci/ci.md#dav-eq-003)
once per configuration.

`apply_spin_squared` uses the opposite-spin loop with the integral replaced
by the pattern of [`SPN-EQ-001`](../formulation/ci/ci.md#spn-eq-001).
`project_spin` applies the factors of [`SPN-EQ-003`](../formulation/ci/ci.md#spn-eq-003)
in the stated order; $\Sigma$ follows from the largest open-shell count of
the space. `apply_one_body` applies, for each source string pair, the alpha
single replacements and diagonal terms with $B_{pq}$ and then the beta ones,
writing into the target space; it is the one-body part of step 1 and 2 with
a different target space and no restriction to admitted source blocks of
the target label.

<a id="eigensolvers"></a>
## Eigensolvers

- **Dense** (`ci.solver` `dense`, or `auto` with block dimension at most the
  [dense limit](#thresholds) of the working type): form the block matrix,
  check symmetry to the metric allowance, diagonalize all of it, form
  clusters and apply the joint resolution of
  [`CI-EQ-006`](../formulation/ci/ci.md#ci-eq-006) to every cluster, keep the
  lowest roots of the requested spin. All of it runs on
  $\hat H_{\mathcal A}-E_{\mathrm{shift}}$ with the shift defined for Davidson
  below (since the [backend fix](#dense-shift)).
- **Davidson** (`davidson`, or `auto` above the dense limit): the subspace
  method of [`DAV-EQ-001`](../formulation/ci/ci.md#dav-eq-001) and
  [`DAV-EQ-002`](../formulation/ci/ci.md#dav-eq-002), run on
  $\hat H_{\mathcal A}-E_{\mathrm{shift}}$ with $E_{\mathrm{shift}}$ the lowest
  spin-averaged diagonal element $\bar H_{\Phi}$ of the block (it exists in
  every block, unlike the reference diagonal) and added back to the Ritz
  values; the shift removes the large constant from the residual rounding
  floor, which matters in binary32 (calibrated in part C).
- **Start vectors**: rank the determinants of the block by $\bar H$ (ties by
  determinant index); take them in that order, apply `project_spin` to each
  unit vector, orthogonalize by classical Gram–Schmidt applied twice
  against the vectors already kept, and discard a vector whose norm falls
  below $\sqrt e$ of its norm before orthogonalization (for example a
  closed-shell determinant projects to zero for $\mathcal S>0$). Continue
  down the ranking until
  $\min(d_{\mathcal S},\max(2n_{\mathrm{roots}},n_{\mathrm{roots}}+4))$ vectors
  are kept or the block is exhausted.
- Maximum subspace $\max(8n_{\mathrm{roots}},24)$; on reaching it, restart from
  the current $\min(2n_{\mathrm{roots}},m)$ lowest Ritz vectors. Guard
  $\eta_k=\sqrt e\max(1,|\theta_k|)$ on the shifted values. Project every
  correction and every restart vector. If every correction of the
  unconverged roots is discarded, stop with `numerical_failure`
  (stagnation). After the last iteration recompute residuals and spin
  expectations from the final vectors, not from the subspace.
- On the Davidson path the subspace is spin projected, so the spin
  resolution of [`CI-EQ-006`](../formulation/ci/ci.md#ci-eq-006) is not
  applied; clusters of computed roots are formed only for labels
  ([`CI-EQ-013`](../formulation/ci/ci.md#ci-eq-013) and the restriction rule).
- Iteration cap `ci.max_iterations` (default 100) counts Davidson iterations;
  exhaustion is `not_converged` with no partial result.
- The Davidson routine lives in `linalg` and only sees callbacks; it does
  not know that a projector is a spin projector.

### Solver details (clarified in implementation (M7 part C))

- [`solve_block(space, replacements, ham, options)`](../../modules/ci/include/mahoqc/ci/solver.hpp)
  takes one explicit label
  and the spin of the space. The driver will handle `all` and precharge
  storage in F. `SolverOptions` takes the M3 default gradient and energy
  thresholds as the residual and change defaults. Explicit values must
  be finite and at least one working spacing at one in hartree; smaller
  tolerances are refused, not silently raised. The [generic real solver](../../modules/linalg/include/mahoqc/linalg/davidson.hpp)
  accepts a shifted action, diagonal
  view, optional projector and streamed candidate vectors. Subtract the
  shift from the core **before** multiplying and accumulating, not from a
  rounded product. Test energy changes before restoring the offset; retain
  the shifted Ritz value for the fresh residual too.
- A projected zero cannot be normalized. Screen the projection against
  the original norm as well as screening twice-orthogonalized vectors
  against their projected norm. Orthogonalize against the entire basis,
  including converged directions; append surviving corrections in root
  order up to capacity. At capacity solve once before restarting, reuse
  product storage for retained vectors and rebuild their images. Cap
  storage by the projected dimension. If all residuals pass but a previous
  value is absent or the change test fails, repeat Rayleigh–Ritz without
  expansion to confirm stationarity. Stagnation concerns a nonempty set
  of failed residuals with no surviving correction. As with any restricted
  start, residual convergence cannot certify absence of a lower root in
  an invariant subspace unseen by the guesses.
- Dense symmetry uses the [M4 gate](symmetry.md#arithmetic-gates) at block
  dimension times the larger of one and the largest absolute matrix entry,
  on the largest absolute skew difference. Cluster by consecutive gaps
  (inclusive) over the whole sorted block before spin selection, using the
  largest fresh residual and absolute energy there. A singleton already
  spans its spin and energy group; check its spin too. Sort again after
  resolution. Count all Hamiltonian calls including fresh checks. Dense
  solves have no Davidson iterations; their shift is described
  [below](#dense-shift). Both paths require a fresh
  Euclidean residual at most $\tau_r$ for every normalized root returned.
  For dense solves this test follows joint resolution, energy ordering and
  spin selection; neither the preliminary cluster scale nor unrequested
  roots are tested against this limit. Only Davidson tests energy changes.
- In addition to returned columns and small projected eigenproblems, the
  iterative path uses the basis, images and at most four simultaneous
  working vectors including the diagonal and projector scratch. Rank
  indices are needed only during initialization, before allocating images.
  Dense rotations operate row by row on the overwritten Hamiltonian;
  projected workspace scales with cluster width, not the number of clusters.

<a id="dense-shift"></a>
### Shift and returned values of dense solves (2026-12-22)

The residual limit is absolute, but diagonalizing and checking the matrix
with its constant part leaves roundoff proportional to the total energy.
In binary32 water full CI this reached the limit on some BLAS kernels
([measurements](../verification/ci.md#dense-backend-fix)). Hence:

- Subtract the lowest spin-averaged diagonal element of the block, as in
  Davidson, in every Hamiltonian application: assembly, the residuals for
  the cluster scale, cluster resolution, the final check and the angular
  resolution. Eigenvectors, residuals and gaps are mathematically unchanged.
- For each returned normalized vector take the Rayleigh quotient of the image
  that is computed for its final residual, the one-vector case of
  [`DAV-EQ-001`](../formulation/ci/ci.md#dav-eq-001). It minimizes the residual
  for that vector and removes the value error of the eigensolver, which
  scales with the width of the whole spectrum. Then sort again: quotients of
  degenerate roots can exchange by roundoff.
  The reported residual therefore does not show the roundoff of the image
  along the vector itself; the verification record bounds it in binary64.
  Roots rotated afterwards by the angular resolution take the eigenvalues of
  their projected cluster matrix instead and a residual from a new image, which
  does include that roundoff.
- Restore the shift last, in the returned energies and the first omitted
  energy, and report it in `solver[].shift`.
- The symmetry check and the cluster width keep the scales of the unshifted
  operator (shift restored on the diagonal and in the energies). No limit
  changed.

There is no additional Hamiltonian application. The diagonal vector is
released before the matrix is allocated, so the memory charge is unchanged.
A mid-spectrum shift was rejected: it leaves the lowest roots far from zero.

<a id="thresholds"></a>
## Thresholds

With $p$ bits, $e=2^{1-p}$ as in [M3](scf.md#thresholds), and powers
evaluated in the working type in the same way:

| Key or quantity | Meaning | Default |
| --- | --- | --- |
| `numerics.thresholds.ci_residual` | Largest final residual norm $\tau_r$ on either path, hartree | $8e^{3/4}$ |
| `numerics.thresholds.ci_energy_change` | Largest Ritz value change $\tau_E$ in the last Davidson iteration, hartree | $16e^{4/5}$ |
| $\tau_{\mathcal S^2}$ (not an input) | Spin acceptance of [`SPN-EQ-004`](../formulation/ci/ci.md#spn-eq-004) | $8\sqrt e$ |
| $\tau_{\mathrm{ang}}$ (not an input) | Absolute angular eigenvector residual and acceptance of [`CI-EQ-012`](../formulation/ci/ci.md#ci-eq-012) | $8\sqrt e\max(1,\omega)$, $\omega=\max_{\mathrm l}a_{\mathrm l}^2$ (linear) or $\max_{\mathrm l}\ell_{\mathrm l}(\ell_{\mathrm l}+1)$ (atom) over the active levels |
| $\delta_{\mathrm c}$ (not an input) | Cluster tolerance for [`CI-EQ-006`](../formulation/ci/ci.md#ci-eq-006) and [`CI-EQ-013`](../formulation/ci/ci.md#ci-eq-013) | $\max(8\sqrt e L_E,4\max_k\lVert r_k\rVert)$, $L_E=\max(1\ \mathrm{hartree},\max_k\lvert\theta_k\rvert)$ |
| $\eta_k$ (not an input) | Preconditioner guard | $\sqrt e\max(1,\lvert\theta_k\rvert)$ |
| Generator checks (not an input) | Allowance for the last three relations of [`CI-EQ-009`](../formulation/ci/ci.md#ci-eq-009) | M4 [arithmetic gate](symmetry.md#arithmetic-gates) $a_q$ with $q$ the retained AO dimension, times the generator scale $\max(1,\omega)$ |
| Dense limit (not an input) | Largest block dimension for `auto` to choose the dense path | 1024 for binary32 and binary64, 256 for binary128 and MPFR |

| Type ($p$) | $\tau_r$ | $\tau_E$ | $\tau_{\mathcal S^2}$ | $\tau_{\mathrm{ang}}/\max(1,\omega)$ |
| --- | ---: | ---: | ---: | ---: |
| binary32 (24) | 5.13e-5 | 4.63e-5 | 2.76e-3 | 2.76e-3 |
| binary64 (53) | 1.46e-11 | 4.80e-12 | 1.19e-7 | 1.19e-7 |
| binary128 (113) | 4.14e-25 | 1.71e-26 | 1.11e-16 | 1.11e-16 |
| MPFR (256) | 2.14e-57 | 6.22e-61 | 3.32e-38 | 3.32e-38 |

The residual and energy defaults reuse the M3 formulas for the orbital
gradient and the energy change, so a CI run is converged at least as tightly
as its reference. Adjacent values of $\mathcal S(\mathcal S+1)$ differ by at
least two, so $\tau_{\mathcal S^2}$ separates spins with a wide margin while
rejecting visible contamination. Adjacent admissible values of $\Lambda^2$
differ by at least one and those of $\mathcal L(\mathcal L+1)$ by at least two;
the eigenvector error enters $v$ at second order
([`CI-EQ-118`](../derivations/ci/ci.md#ci-eq-118)) and rounding scales with
the squared generator norm, hence the factor $\omega$. If
$\tau_{\mathrm{ang}}\ge1/4$ the nearest value would not be safely unique and
the labels of the run are null, with the values reported.

Angular residual, clarified in implementation (M7 part E) (owner decision
2026-12-22, E-04): on a unit vector the residual norm has the same squared
angular units as the expectation. Use the route tolerance directly and
inclusively, not its square or an energy tolerance. The second-order value
estimate does not bound this residual; calibrate it separately.

The cluster tolerance stays of order $\sqrt e$ on purpose. Joint resolution
preserves exact splittings in an invariant subspace, but larger clusters
require more work and workspace (clarified in implementation (M7 part C)).
A tolerance of order $e\|H\|$ would leave roots of different spin with gaps between about
$e\|H\|$ and $e^{3/4}\|H\|$ unclustered; the dense eigensolver mixes such
roots enough to fail the spin acceptance
([`CI-EQ-111`](../derivations/ci/ci.md#ci-eq-111)).

The dense limit is per type because the eigensolver has cubic cost and
software arithmetic is expensive. Clarified in implementation (M7 part C):
count one Hamiltonian application per column to assemble the matrix, one
per eigenvector for the cluster residual scale, one per member of each
nonsingleton cluster to resolve energy, and one per returned vector for
the final residual. The [measurements](../verification/ci.md#part-c-results)
retain the reviewed limits and the default 100 iterations; these are not
performance or convergence guarantees. The angular tolerance and generator
allowance are calibrated in part E and the 1024 MiB budget is enforced by
the driver in F.

## Reference policy (as in M6)

Run [M3/M4](scf.md) afresh with `method.name` `rhf` or `rohf` in the working
real type; `uhf` is `unsupported` (owner decision). A compatible M3 restart
may serve as the initial guess only. Before CI apply the
[M6 reference checks](mp2.md#gates): the last history row's absolute energy
change and maximum residual strictly below the smaller of the requested
threshold and the M3 default; the metric defect $\|C^TSC-I\|_F\le\tau_X$ ([below](#metric-step));
the canonical defect $r$ and the resolution $d$ and gate $g$ of M6, used here
only at orbital cuts. CI has no energy denominators, so no reference gap is
required except at a cut. Broken spatial symmetry requires a compatible
group or `symmetry.enabled: false`, as in M6.

<a id="metric-step"></a>
**Metric step (implemented on 2026-12-26).** The metric defect is measured
with the accurate product and limited by $\tau_X$ of
[linear algebra](linear-algebra.md#metric-orthonormality) in place of $a_K$; `ci_metric` reports the limit in use. The levels
of the [re-adaptation](#abelian-re-adaptation) use the accurate $SC$; levels and generators keep
their limits. A spectrum without a limit is refused as in [MP2](mp2.md#metric-step).
The re-adaptation uses the final M4 frame unchanged.

The inactive Fock matrix and inactive energy of
[`CI-EQ-002`](../formulation/ci/ci.md#ci-eq-002) come from the existing public
call `scf::spin_fock(problem, scf::Method::rhf, P_I, P_I, compensated)` of
`modules/scf/include/mahoqc/scf/scf.hpp`, with the unit-occupation inactive
density $P_{\mathcal I}=C_{\mathcal I}C_{\mathcal I}^T$ passed as both spin
densities and `compensated` equal to the flag of the reference run. For
method `rhf` the call returns the Fock matrix of the total density
$2P_{\mathcal I}$, $h+\mathcal J[2P_{\mathcal I}]-\tfrac12\mathcal K[2P_{\mathcal I}]=h+2\mathcal J[P_{\mathcal I}]-\mathcal K[P_{\mathcal I}]$
([`RHF-EQ-001`](../formulation/scf/hartree-fock.md#rhf-eq-001)), in its alpha
member, and the energy parts $E_1=\operatorname{Tr}(2P_{\mathcal I}h)$ and
$E_2=\tfrac12\operatorname{Tr}(2P_{\mathcal I}G)$; their sum is
$\sum_{i}(h_{ii}+F^{\mathcal I}_{ii})=E_{\mathcal I}$. Then
$F^{\mathcal I}=C_{\mathcal A}^T(\cdot)C_{\mathcal A}$ over the active columns and
$E_{\mathrm{core}}=E_{\mathrm{nuc}}+E_1+E_2$. Without inactive orbitals the call
is skipped.

<a id="orbital-selection"></a>
## Orbital selection and order

- Order inside each M3 occupation class (closed, open, virtual) by orbital
  energy, then M4 catalogue, copy and row; after re-adaptation, by
  $\mathcal H$ label inside a level. The active order is closed (without
  inactive), open, virtual. This order defines string orbital numbers.
- `ci.frozen_core` $f$ (CIS, CISD, full CI; default 0): the $f$ lowest closed
  orbitals; whole levels; a cut needs a gap larger than $g$, as for M6. For
  ROHF only closed orbitals can be frozen.
- CASCI requires `ci.active_orbitals` $n_{\mathcal A}$ and
  `ci.active_electrons` $N_{\mathcal A}$, and rejects `ci.frozen_core`.
  $(N-N_{\mathcal A})/2$ must be an integer between zero and the number of
  closed orbitals; the active set is the remaining closed orbitals, all open
  orbitals and the lowest virtual orbitals up to $n_{\mathcal A}$; there must
  be enough virtual orbitals, and both cuts are whole levels with resolved
  gaps. Explicit orbital or per-label lists are deferred.

<a id="abelian-re-adaptation"></a>
### Abelian re-adaptation

The blocking group is $\mathcal H$ = `symmetry::aufbau_subgroup(G)`
(`modules/symmetry/include/mahoqc/symmetry/geometry.hpp`), the maximum
commuting sign subgroup of the final working group across all names and
embeddings with the M4 tie rule; it is the call M4 itself uses for descent,
so no second selection rule exists. For $\mathcal G$ already of sign type it
returns $\mathcal G$. Build the catalogue and adapted frame of $\mathcal H$
with the public M4 calls on the same geometry, basis and metric. For every
level of the final MOs (one copy of a $\mathcal G$ species) with columns
$C_{\mathrm l}$, and every $\mathcal H$ label $t$ in catalogue order, form
$M_t=Y_t^TY_t$ with $Y_t=B_{\mathcal H,t}^TSC_{\mathrm l}$. Its eigenvalues
must lie within $a_{2K_{\mathrm r}}$ of zero or one; eigenvectors with value
one give the new columns $C_{\mathrm l}W_t$, each with its largest component
positive. The multiplicities must add up to the level width. The orbital
energy and class are those of the level. Symmetry off gives the identity
group and no rotation.

<a id="ci-part-d"></a>
### Reference interface (clarified in implementation (M7 part D))

- [`partition_orbitals`](../../modules/ci/include/mahoqc/ci/orbitals.hpp)
  borrows a fresh successful solve as in M6. The caller supplies the same
  problem, options, result and (only with blocking) final group, adaptation,
  basis and overlap. Do not call the preparation callback again. For ROHF
  compare the reported energies with the **single** Roothaan operator of
  [`ROH-EQ-002`](../formulation/scf/hartree-fock.md#roh-eq-002), not with
  either physical spin Fock separately. In the common MO frame use the
  difference of beta and alpha Focks for the open exchange and the diagonal
  half occupations for the weights. As in M6 the defect affects cuts only.
- Test a gap strictly inside the closed or virtual class, never between
  classes. Selecting none or all of a class makes no cut in it. Diagnose a
  split copy before an unresolved gap. The inactive CASCI cut belongs to
  `ci.active_electrons`, the virtual cut to `ci.active_orbitals`.
- Keep zero-based input slots for each level. After rotation these identify
  the **source level and slot**, not necessarily an unchanged orbital.
  Keep the level rotation in source-row by output-column order, with the
  largest absolute component of each rotation column positive (first wins
  ties). The partition owns the gathered inactive and active matrices for
  [part B](#hamiltonian-action). Build `ActiveOrbitals` by active column
  and $\mathcal H$ catalogue ordinal, not level traversal, label encounter
  or code order. Use the final M4 frame unchanged. For a continuous
  parent, generator indices refer to its M4 finite frame-sign list (the
  full $\mathcal H$); there is no indexed list of all continuous operations.
  Use the continuous parent's axes for those signs: classifying the
  finite D2h subgroup in isolation can permute its equivalent twofold axes.
  With symmetry disabled only the identity name and catalogue are needed.

<a id="generators"></a>
### Rotation generators

Only when the final working group is C∞v, D∞h or O(3) (not after descent,
not for a requested subgroup, not with symmetry off;
[formulation](../formulation/ci/ci.md#full-group-labels)):

1. For each shell and each axis $k\in\mathcal K$ form $\dot T_k^{\mathrm{cart}}$
   by [`CI-EQ-113`](../derivations/ci/ci.md#ci-eq-113): integer coefficients
   from the multi-indices, times the M2 normalization ratio, in M2 Cartesian
   order; for spherical shells solve
   $\mathsf U^{(\ell)}\dot T_k^{\mathrm{sph}}=\dot T_k^{\mathrm{cart}}\mathsf U^{(\ell)}$
   with the dual rows M4 already uses. The axes are those of the frame of
   $\mathcal H$, with z on the molecular axis for linear groups, and the
   rotation is about the frame origin.
2. Assemble the block-diagonal $\dot T_k$ and form
   $A_k=C_{\mathcal A}^T(S\dot T_k)C_{\mathcal A}$ with the re-adapted active
   columns; set $A_k\leftarrow\tfrac12(A_k-A_k^T)$ only after checking that
   the symmetric part is within the allowance.
3. Check the off-level blocks, $A_z^2=-a_{\mathrm l}^2I$ on axial levels and
   $\sum_kA_k^2=-\ell_{\mathrm l}(\ell_{\mathrm l}+1)I$ on atomic levels against
   the M4 labels ([`CI-EQ-009`](../formulation/ci/ci.md#ci-eq-009)) to the
   [generator allowance](#thresholds); failure is `numerical_failure` naming
   the check, the level and the measured defect.

No integral is computed for the generators.

<a id="labels"></a>
## Labels

- Abelian labels are the labels of the $\mathcal H$ catalogue from M4
  (local ordinals, not Mulliken names), reported with their characters on
  the generators of $\mathcal H$ in M4 order and the code
  $b(\Gamma)=\sum_{j}2^{j-1}[\chi^{[\Gamma]}(g_j)=-1]$, so that the code of a
  product is the bitwise exclusive or.
- `ci.species` names the target label or `"all"`. The default is `"all"`
  for `cis` and the label of the reference determinant (product of the
  open-shell labels) for `cisd`, `casci` and `fci` (settled in review,
  2026-12-19). `ci.roots` counts roots per label; under `"all"` each label
  with spin-$\mathcal S$ states returns $\min(n_{\mathrm{roots}},d_{\mathcal S})$
  roots and reports the count ([`CI-EQ-005`](../formulation/ci/ci.md#ci-eq-005)).
- **Angular-momentum route** (owner decision on the review, 2026-12-19). For
  each computed root, apply `apply_one_body` with each $A_k$ into the image
  space of label $\Gamma_{\mathrm t}\otimes\Gamma(R_k)$ and form $v$ of
  [`CI-EQ-011`](../formulation/ci/ci.md#ci-eq-011); resolve clusters of one
  block and one spin by [`CI-EQ-013`](../formulation/ci/ci.md#ci-eq-013) (the
  same routine as the spin resolution); require the full angular residual
  gate before assigning and checking the integer by
  [`CI-EQ-012`](../formulation/ci/ci.md#ci-eq-012). A cut nonsingleton
  cluster gives null labels to its members. The route
  needs no `"all"`.
- **Restriction rule** for every other $\mathcal G\ne\mathcal H$, only with
  `"all"`: roots of all labels and the same spin are grouped into clusters
  by $\delta_{\mathrm c}$; a cluster with coverage from every block gets the
  label of a $\mathcal G$ species when exactly one species restricts to its
  multiset of Abelian labels and
  no sum of two or more species does; otherwise null. With one requested
  label the full-group label is null unless $\mathcal G=\mathcal H$. Its reach
  is stated plainly in the [formulation](../formulation/ci/ci.md#full-group-labels):
  E and T species of cubic groups and most degenerate patterns give null.
- **Label strings** of the angular route. Linear molecules use the M4 linear
  names by $\Lambda$: `sigma`, `pi`, `delta`, `phi`, then `m<Lambda>` (for
  example `m4`), with `_g` or `_u` from the inversion character of the root
  label (D∞h only) and, for $\Lambda=0$ only, `+` or `-` from the character
  under a mirror of $\mathcal H$ containing the axis, written as M4 does:
  `sigma_g-`, `sigma_g+`, `pi_u`, `delta_g`, `sigma+`. Atoms use `S`, `P`,
  `D`, `F`, `G`, `H`, `I`, `K` for $\mathcal L=0,\ldots,7$ and `L<n>` above
  (for example `L8`), always followed by `_g` or `_u` from the inversion
  character, because many-electron parity is not natural in general (the
  nitrogen quartet ground state is `S_u`). They correspond to the M4 orbital
  names `l0`, `l1`, ... of one-electron levels, which imply natural parity
  and therefore carry no suffix; the many-electron names differ so that the
  two cannot be confused. Spin is not part of the label; it is reported in
  `spin`.
- Character evaluation of CI vectors under non-Abelian operations of
  finite groups is not part of M7.

<a id="ci-part-e"></a>
### Label interfaces (clarified in implementation (M7 part E))

- The partition owns an optional `AngularRoute`. Use the final M4 group,
  never the detected precursor. `symmetry::rotation_derivative` exposes
  M4's differentiated shell action with identity shell map; the direction
  is a column of the continuous parent's frame in input coordinates. The
  generator checks use Frobenius norms per source level (symmetric part,
  off-level rows, and squared action minus its target on the level), with
  the retained rank before orbital cuts. The empty active set has scale
  one and zero defect. Derive coordinate codes from the M4 sign masks on
  the ordered generators, not the reclassified finite subgroup axes.
- `apply_one_body` requires the same two string spaces, model and spin,
  disjoint vectors and tables covering the **union** of source and image
  groups. As for the Hamiltonian, gather by adjoint replacements on the
  output string (no transpose assumption about the input matrix). For
  the cluster Gram matrix apply the skew generator back from its image
  with a minus sign. This uses one image and a source work vector rather
  than an image per root. Measure final values directly by squared norms.
- Pass the route to `solve_block` for angular resolution. Use its block
  cluster width and the returned spin-selected columns. If fewer roots than
  the spin dimension were returned, leave a final nonsingleton cluster
  unrotated and unlabelled. Test returned singletons directly without a
  lookahead root. For joint resolution regroup by the nearest admissible
  value, restore energy order and signs and recheck spin and Hamiltonian
  residual after rotation. Test angular acceptance on the final vectors.
- Angular gate, clarified in implementation (M7 part E) (owner decision
  2026-12-22, E-04): on both paths, for each final column accumulate the
  negative reverse actions from the XOR images into one source vector.
  Use one temporary image and one reverse work vector. Subtract $vx$ once
  after summing axes and test the full norm, not a cluster projection or
  a difference of moments. Failure preserves the value without number or
  name; the separate renewed Hamiltonian residual remains mandatory.
- For finite groups `restriction_labels` takes summaries for one spin in
  caller order. Cluster across labels using the returned energies and
  residuals. Restrict the **entire** parent catalogue (including absent
  orbital species and both conjugate members) on products of the recorded
  generators. Test decompositions with repetitions, not just uniqueness
  among single species.
- Coverage, clarified in implementation (M7 part E) (owner decision
  2026-12-22, E-05): off and equal groups map directly. Otherwise `all`
  is necessary but not sufficient. Supply all returned roots plus one
  `BlockCoverage` per XOR code, not catalogue ordinal, for this spin.
  Explicitly mark counted zero-state blocks exhausted. Forward `solve_block`
  evidence unchanged: exhausted if all spin roots returned, otherwise the
  first omitted matching-spin energy from dense ranking or the last returned
  Davidson energy. No extra solve. Use restored energies throughout. Missing
  or default entries are unknown. At each cluster maximum $E$, require every
  code exhausted or its bound minus $E$ strictly greater than the global
  restriction width, even for codes absent from this cluster. Otherwise
  leave just that cluster null.

<a id="executable-contract"></a>
## Executable contract

`mahoqc-ci` follows the [common invocation](runtime-model.md), JSON on
stdout, additive input v2 and output v3, the [SCF inputs](scf.md#input-document)
and a required top-level `ci` object registered in the IO allowlist for
this executable only. Unknown keys are rejected.

| Member of `ci` | Type, range and default |
| --- | --- |
| `method` | Required: `cis`, `cisd`, `casci`, `fci` |
| `multiplicity` | Integer $2\mathcal S+1\ge1$; default the system multiplicity |
| `twice_ms` | Integer $2\mathcal M_S$ with $\lvert\mathcal M_S\rvert\le\mathcal S$ and the parity of the electron count; default `multiplicity` minus one |
| `roots` | Integer at least one, counted per label; default 1 |
| `species` | Abelian label or `"all"`; default `"all"` for `cis`, the reference label otherwise |
| `frozen_core` | Integer from zero to the number of closed orbitals; default 0; not for `casci` |
| `active_orbitals`, `active_electrons` | Integers; required for `casci`, rejected otherwise |
| `solver` | `auto`, `davidson`, `dense`; default `auto` |
| `max_iterations` | Integer at least one; default 100 |
| `memory_mib` | Positive integer, MiB of additional CI payload; default 1024 |
| `leading_determinants` | Integer at least zero; default 5 |
| `write_integrals` | Boolean; default false |

```json
{
  "schema":{"name":"mahoqc-input","version":2},
  "system":{"geometry":{"file":"water.xyz"},"charge":0,"multiplicity":1},
  "basis":{"name":"sto-3g"},"method":{"name":"rhf"},
  "numerics":{"scalar_type":"binary64"},
  "ci":{"method":"cisd","frozen_core":1,"roots":2}
}
```

The output keeps the HF results and side-cars of M3/M4 and adds
`results.ci`:

| Member | Contents |
| --- | --- |
| `method`, `multiplicity`, `twice_ms` | Echo of the model and spin |
| `space` | `levels`: the excitation levels $L$ admitted (for example `[1]` or `[0,1]`; null for `casci` and `fci`); `reference_multiplet_excluded`: boolean; `equals_determinant_truncation`: true for RHF `cis`/`cisd`, false for ROHF `cis`/`cisd`, null for `casci`/`fci`; `note`: for ROHF `cis`/`cisd` the fixed English text "The class-sector space contains the determinant ROHF CIS/CISD space and further determinants; see the manual.", with `CIS` or `CISD` as appropriate, otherwise null |
| `blocking` | Parent and blocking group, generators (zero-based parent operation indices), labels with characters and codes |
| `orbitals` | Inactive original MO IDs; active orbitals with ID, class, label, level and energy; number of secondary orbitals |
| `core_energy`, `reference_energy` | $E_{\mathrm{core}}$ and the M3 total energy, hartree |
| `blocks` | Per label: determinants, configurations, spin-$\mathcal S$ dimension $d_{\mathcal S}$, roots returned, strings per spin |
| `solver` | Kind, iterations, Hamiltonian applications, largest subspace, shift |
| `angular_route` | Null, or the operator (`lambda_squared` or `l_squared`), the axes, $\omega$ and the largest generator-check defect |
| `roots` | Per root: label, `energy`, `relative_energy`, `spin_squared`, assigned `spin`, `residual`, `full_group_label` (string or null), `angular_momentum` (null, or {`operator`: `lambda_squared` or `l_squared`, `value`: $v$, `quantum_number`: integer or null}), `leading` determinants with coefficient and an occupation string over active orbitals (`2`, `a`, `b`, `0`) |

`angular_momentum` is null when the route does not apply. When it applies,
`value` is always reported, and `quantum_number` and `full_group_label` are
null when the acceptance of [`CI-EQ-012`](../formulation/ci/ci.md#ci-eq-012)
fails, the angular eigenvector gate fails or a nonsingleton cluster is cut.

The optional side-car `ci_integrals` follows the
[side-car rules](side-car-format.md): $F^{\mathcal I}$ as
$[n_{\mathcal A},n_{\mathcal A}]$ and $(pq|rs)$ as
$[n_{\mathcal A},n_{\mathcal A},n_{\mathcal A},n_{\mathcal A}]$, packing
`none`, with $E_{\mathrm{core}}$ and the labels inline. No CI-vector side-car
is written in M7; M8 consumes vectors through the library API. Thresholds
join the top-level record: `ci_residual`, `ci_energy_change`,
`ci_spin_squared`, `ci_angular`, `ci_cluster`, `ci_generator` and the
M6-style `ci_resolution`, `ci_gap`, `ci_metric`.

| Condition | Kind and location |
| --- | --- |
| Unknown key, bad type or value | `invalid_input` at the path |
| `method.name` `uhf`, unavailable or complex scalar | `unsupported` at `method.name` or `numerics.scalar_type` |
| Spin, projection or parity inconsistent | `invalid_input` at `ci.multiplicity` or `ci.twice_ms` |
| Frozen core or CASCI counts out of range, split level, unresolved cut | `invalid_input` at the offending key |
| Unknown label | `invalid_input` at `ci.species` |
| Explicit label with fewer spin-$\mathcal S$ states than roots, or `"all"` with no label having a spin-$\mathcal S$ state | `invalid_input` at `ci.roots` |
| Payload above the memory limit | `invalid_input` at `ci.memory_mib` |
| Count or index beyond the representable range | `unsupported`, null |
| Final dense or Davidson residual above the limit (clarified in implementation (M7 part C)) | `numerical_failure`, null, naming the check and measured norm; dense also reports the limit |
| SCF or Davidson iteration exhaustion | `not_converged`, null |
| Reference check, re-adaptation, symmetry, generator check, stagnation, spin acceptance, angular-momentum label consistency or arithmetic failure | `numerical_failure`, null, naming the check and its measurement |
| Impossible internal mapping | `internal_error` |

Exit status 0 on success, 1 on error; no partial results. Validation order
follows [M6](mp2.md#failure-order): CI keys and counts that need no orbitals
are checked before the SCF; cuts, labels and dimensions after it. A label
whose spin-$\mathcal S$ count is below `ci.roots` under `"all"` is not an
error; the count returned is reported in `blocks`.

<a id="ci-part-f"></a>
### Executable details (clarified in implementation (M7 part F))

- The [CI manual](../manual/mahoqc-ci.md#warnings-and-errors) lists the
  recognized complex names; unknown names are invalid. Active contraction
  range failures identify CI, slot, column and AO, not MP2. They mean a value
  that is not finite. A nonzero product that rounds to zero counts as zero
  since the owner decision of 2026-12-27, with the
  [bound of M6](mp2.md#lost-products). It replaces the decision of 2026-12-24,
  which refused such a product, as for LiH at 3.0 bohr in binary32, because
  there was no error bound then.
- Require `ci.method` (no implicit model). Resolve the species default after
  partitioning. Replay the expanded `input`, including both CI threshold
  controls and the M3 guess archive, not the result file as a restart.
  As in M6 only `mahoqc-scf` is a file guess. The driver uses the public
  partition and `solve_block` interfaces directly, summarizing and releasing
  columns per label rather than retaining a second all-block result type.
- `blocks`, `solver` and `roots` are arrays in catalogue order, with roots
  energy ordered within label. Empty requested blocks have counts only.
  Report each local cluster width in `solver`, their maximum in `ci_cluster`.
  `results.ci_integrals` holds two descriptors `one_body`, `two_body`;
  `results.ci` supplies the core, active counts and labels. See the
  [field dictionary](../manual/mahoqc-ci.md#output).
- The converter takes a dedicated JSON object `source` (output path),
  `file` (target path), and optional `species` (one returned blocking label;
  required if more than one label returned roots). Resolve both paths at
  the converter input, the echoed output directory at the source document.
  Infer type and precision from that run. No system or second set of
  numerics. Publish the closed temporary by atomic hard link, never by
  replacement. A collision (even a dangling link) is `invalid_input` at
  `file`; other publication failures are `io_failure`. See the [converter contract](../manual/mahoqc-fcidump.md).
- Transform first with the full MiB allowance; charge unique plus dense at
  expansion, then release unique. Charge strings before enumeration including
  construction temporaries. Per covered string with `e` electrons and `v`
  vacancies reserve `e*v` off-diagonal singles and `choose(e,2)*choose(v+2,2)`
  pairs (only pair replacements include the removed slots). Include both
  offset arrays, coverage,
  construction scratch, and the union of image groups; share equal spin
  spaces and tables. Add the concurrent solver charge including returned
  columns, root values and residuals, ranking indices and Davidson projected
  matrix. Dense storage includes the matrix and three determinant-length
  vectors (energies, work and spin image). Keep the returned arrays live
  for angular resolution but do not sum the two phases' scratch. See the [memory scope](../manual/mahoqc-ci.md#memory).

## Memory and size

Before allocation, charge the CI payload in bytes of the working type
(MPFR: object plus significand): Davidson vectors and their products,
$2m_{\max}$ arrays of the block dimension plus four work arrays; the dense
matrix on the dense path; the image workspace of the generators (one largest
image and two source vectors reused across axes and roots, as in part E); the two-electron array
$n_{\mathcal A}^4$; string and replacement tables including the image
groups. Refuse above `ci.memory_mib`; no disk. Index arithmetic is checked
in `Index`; a determinant count beyond its range is `unsupported`.

Corrected in M8 part E (owner decision of 2026-12-23): the significand of an MPFR number includes the word in which
MPFR keeps its number of limbs, which was missing. The charge of the program for the expanded integrals and the solver and that of the
density matrices both use `rdm::scalar_bytes`. The plan of the integral transformation (`posthf::transform_active`), which is
compared with the same `ci.memory_mib`, had its own size without the word until it was corrected on 2026-12-24 (owner decision;
reviewed and judged on 2026-12-24). All of them now use the [size defined in `core`](scalar-types.md#stored-size). With the larger
charge the batches of the first index in the transformation may keep their width or become narrower, or the run may be refused. If
the runs before and after the correction both succeed in the same numerical context, their integrals are the same, bit for bit; this
says nothing about plans or about which value that is not finite is reported. An MPFR run that was accepted close to
`ci.memory_mib` can be refused now, also without `ci.density`; the binary types are unchanged. The
charge of `ci.density` is in the [M8 design](rdm.md#memory-part-e).

## Determinism

One numerical context per run. All loops have a fixed order and every output
element has one owner (a design rule kept for future threading). Results
are reproducible under the conditions of the [runtime model](runtime-model.md);
no promise beyond them is made. Each root vector is normalized and its
largest-magnitude coefficient made positive, the lowest index winning ties.
Inside a degenerate cluster the vectors are not unique; regressions compare
energies, spin expectations, angular-momentum values and cluster-invariant
quantities only.

<a id="integral-file-converter"></a>
## Integral-file converter

`mahoqc-fcidump` reads a JSON input naming a `mahoqc-ci` output written with
`ci.write_integrals: true` and a target file name, checks the side-car
checksums, and writes the records of [`CI-EQ-007`](../formulation/ci/ci.md#ci-eq-007)
as text: a header with the namelist group `FCI` and the variables `NORB`
($n_{\mathcal A}$), `NELEC` ($N_{\mathcal A}$), `MS2`, `ORBSYM` and `ISYM`, as
defined by [Knowles and Handy (1989)](../references/bibliography.md#knowles-1989),
pp. 80–81. Decisions settled in review on 2026-12-19:

- `MS2` is $N^{\mathcal A}_{\alpha}-N^{\mathcal A}_{\beta}=2\mathcal M_S$ of the
  run. The paper describes it as twice the spin with the determinants at
  the maximal projection; the two agree at the default
  $\mathcal M_S=\mathcal S$, and the converter output states which projection
  was used.
- `ORBSYM` holds the codes $1+b(\Gamma_p)$ and `ISYM` is
  $1+b(\Gamma_{\mathrm t})$, the exclusive-or code of the
  [labels](#labels) plus one; the output JSON prints the code-to-label map.
  With symmetry off every code is 1. An external program with another
  numbering needs a relabelling.
- The group is opened with `&FCI` and closed with `/`, the ISO Fortran
  namelist form; the paper's example uses `$` delimiters and calls the
  syntax implementation dependent. The acceptance test is that the
  documented integral-file reader of PySCF reads the file in the black-box
  comparison; only if it fails is the terminator changed to `&END`, and the
  change is recorded then.

Then two-electron records in increasing compound pair order of $\mathcal U$,
one-electron records with $p\ge q$, and the core-energy record last, one
record per line as value followed by four integers. EOF ends the data.
The four-zero record carries energy, not a terminator; putting it last is
a writer choice. Values are decimal with
enough significant digits to round-trip the working type (17 for binary64).
The output JSON lists the file, its SHA-256, record counts and the
code-to-label map. No reader is part of M7 (owner decision); tests use an
independent reader. An FCIDUMP is written only from a CI run (owner decision
on the review, 2026-12-19; see [out of scope](#out-of-scope)).

<a id="complex-scalars"></a>
## Complex scalars

Not instantiated in M7 because M3 orbitals are real. The real-symmetric
`Eigenpairs<Real>` in `BlockResult` uses the same real type for columns,
energies and residual norms (clarified in implementation (M7 part C)).
A future Hermitian carrier needs `Scalar` columns but `RealOf<Scalar>`
energies and norms; removing the real constraint alone would not suffice.
The integral interface carries a
symmetry tag instead of assuming eightfold equalities, the formulation is
written with conjugation where it matters, and the eigenvector sign rule
would become a phase rule. The converter writes real values only.

<a id="out-of-scope"></a>
## Out of scope by owner decision

- An integrals-only FCIDUMP path (writing the active-space integrals
  without a CI solve) is not offered (owner decision on the review,
  2026-12-19); it is not a deferred item.
- UHF-based CI (owner decision of 2026-12-19).

## Deferred

Configuration-state functions, CASSCF and other orbital optimization,
multireference and selected CI, size-extensivity corrections, explicit or
per-label active lists, root following along geometry scans, character
evaluation of CI vectors under non-Abelian finite-group operations, the
zero-projection coefficient reduction of [`SPN-EQ-106`](../derivations/ci/ci.md#spn-eq-106),
disk storage, integral-file reading, complex scalars and reduced density
matrices (M8).

Notes for M8: vectors and the string layout are taken from the library API
(`ci::BlockResult`, `StringSpace`, `CiSpace`); a vector side-car is added in M8
only if M8 needs a file. The replacement tables of M7 hold single and
same-spin pair replacements; 3- and 4-RDMs on truncated spaces need higher
same-spin replacements, which `StringSpace` supports because it enumerates
and ranks any string group.

<a id="manual-requirements"></a>
## Manual requirements

The manual pages are written with the executables (part F). Besides the
general [manual rules](../../AGENTS.md#docsmanual) they must state:

- for ROHF `cis` and `cisd`, the exact content of the class-sector spaces
  ([`CI-EQ-004`](../formulation/ci/ci.md#ci-eq-004)) and the same statement as
  the output `note`: the spaces contain the determinant ROHF CIS/CISD space
  and further determinants, are spin complete, and are larger than
  determinant ROHF-CIS and, with two or more open orbitals, than the
  configuration-level spin completion of the singles; that they contain
  and exceed the restricted open-shell CIS of Maurice and Head-Gordon
  (1995) ([comparison](../derivations/ci/ci.md#ci-eq-110)); for RHF they
  equal ordinary CIS/CISD;
- when the angular-momentum route applies and when it does not (descent on
  partial filling, a requested subgroup, symmetry off), with the ²Π radical
  and the open-p-shell atom as examples and the suggestion of a
  whole-multiplet reference (for example a high-spin ROHF reference) when
  labels are wanted;
- the label strings, the meaning of `full_group_label: null`, the
  restriction rule and its reach, and the `angular_momentum` member;
- the per-label root count under `"all"` and the defaults of `ci.species`.

<a id="implementation-parts"></a>
## Implementation parts and acceptance

| Part | Acceptance before proceeding |
| --- | --- |
| A. Spaces and spin | Strings of every group, ranks, blocks, replacement signs and the spin operator and projector agree with the independent verifier for every model on small cases; dimension counts equal [`SPN-EQ-002`](../formulation/ci/ci.md#spn-eq-002); the ROHF sector content equals [`CI-EQ-110`](../derivations/ci/ci.md#ci-eq-110) by enumeration; projector identities hold; verifier and symbolic scripts committed. |
| B. Hamiltonian | Inactive Fock and core energy through `scf::spin_fock` against full-space references; `posthf::transform_active` added with the M6 MP2 path bit-identical; `DenseTwoElectron` filled from the unique set; action, exact and spin-averaged diagonals equal the verifier's dense matrices on exact rational integrals for all types. |
| C. Eigensolvers | Generic Davidson (with shift and projected start vectors) and dense path agree with each other and with the verifier; spin selection, the joint cluster resolution of [`CI-EQ-006`](../formulation/ci/ci.md#ci-eq-006) on a library-level case with a same-spin splitting inside $\delta_{\mathrm c}$ and a root of other spin between, guesses and stagnation tested; thresholds, the binary32 shift behaviour and the per-type dense limit calibrated per type and recorded. |
| D. Reference and orbitals | Fresh RHF/ROHF reference checks, frozen core and CASCI selection with cuts, $\mathcal H$ from `symmetry::aufbau_subgroup` and Abelian re-adaptation including non-Abelian parents and linear molecules; symmetry on and off agree. |
| E. Full-group labels | Shell derivatives and generators ([`CI-EQ-008`](../formulation/ci/ci.md#ci-eq-008)) with the level checks of [`CI-EQ-009`](../formulation/ci/ci.md#ci-eq-009); `apply_one_body` into image blocks against the verifier; integer recovery, consistency checks, cluster resolution of [`CI-EQ-013`](../formulation/ci/ci.md#ci-eq-013), null cases and label strings; the restriction rule; $\tau_{\mathrm{ang}}$ and the generator allowance calibrated and recorded. |
| F. Executables | `mahoqc-ci` schema, outputs (including `results.ci.space`, `full_group_label`, `angular_momentum`), errors, side-car and replay; `mahoqc-fcidump` with an independent round-trip reader; manual pages with derivation links, sources and the [manual requirements](#manual-requirements). |
| G. Exit | Regressions `regressions/M000007/`, samples `samples/M000007/`, the bounded PySCF comparison, the source-fidelity reading of the intended sources, provenance and the whole-manual exit review against the [exit criteria](../../ROADMAP.md). |
