# The `scf` module and `mahoqc-scf`

Status: Accepted by the owner on 2026-12-11 with milestone M3. The `scf`
module and `mahoqc-scf` implement it, and it is normative. The [formulation](../formulation/scf/hartree-fock.md)
defines the equations; the [verification plan](../verification/scf.md)
defines the evidence to collect. Implement A (RHF and DIIS), B (UHF), C (ROHF),
then D (regressions, samples and black-box comparison). No later method is
required for an earlier part.

<a id="responsibilities-and-interface"></a>
## Responsibilities and interface

Use public headers only. The executable builds one molecule and one basis.
Set the `integrals` request from `basis.functions`: request only the selected
kind, and pass that `IntegralSet` to the solver as views. Keep its full ERI
array for the entire run. Do not pack the ERIs or compute them on demand.

| Target | Direct dependencies | Role |
| --- | --- | --- |
| `scf` | `core`, `linalg` | Typed math, views and eigensolves; no I/O or diagnostics |
| `mahoqc-scf` | `core`, `io`, `system`, `basis`, `integrals`, `linalg`, `symmetry`, `scf` | JSON, side-cars, numerical context, molecule, basis, integrals and solver dispatch |

The executable uses `system` for spin counts and nuclear energy. The solver
takes these as values; it does not link `system`, `basis` or `integrals`.

Use `scf::solve<Real>` with an in-memory overload taking
`ScfProblem<Real>`: read-only overlap, kinetic, attraction, and rank-four ERI
views in [M2 ordering](integrals.md#ordering),
spin counts and nuclear repulsion. The application builds these from the
molecule and basis; the views are valid until the call returns. Supply
`ScfOptions<Real>` (method enum, effective thresholds, iteration cap) and an
optional typed `ScfGuess<Real>` of AO coefficient blocks. The executable's
restart adapter supplies this guess through a deferred provider invoked after
successful overlap reduction, so restart I/O cannot precede the rank check
(**Clarified in implementation, M3 part A**). Return owning
`ScfResult<Real>` (energy components, orbital/density blocks, occupation counts,
optional spin diagnostic, overlap report, history). Use `linalg` owning
containers and views with column-major layout, signed `Index` dimensions and
checked products. Let $K$ be the selected AO count. Require positive $K$,
three $K$-by-$K$ real symmetric matrices and a real ERI tensor with four
axes of length $K$ satisfying the M2 real permutation symmetries. Require
finite entries and finite nuclear repulsion, $0\le N_{\beta}\le N_{\alpha}$,
and equal counts for RHF even though the API has no multiplicity argument.
Reject invalid typed arguments as `invalid_input`. Check shapes and checked
sizes before reading arrays. Check rank before allocating iterative state.
The executable checks restart metadata and bytes; the solver validates an
optional guess's occupied blocks and metric once, after constructing $X$. All arithmetic runs in `Real` and in the active
numerical context, not a binary64 staging type. M3 instantiates the enabled
real types only; complex orbitals are deferred and would require separate
mathematical and numerical review. Cost is dominated by storing $K^4$ ERIs and
contracting them each iteration; additional memory is $O(K^2)$ including a
bounded DIIS history.

M5 part B adds two public pieces for the gradient, without new mathematics
([`gradients.md`](gradients.md#part-b-clarifications), B2):
`scf::spin_fock` returns the physical spin Fock matrices and energy parts of
given spin densities by the same contraction as `solve`, and
`scf::Orthogonalization` reports the dropped overlap eigenvectors beside the
retained ones.

M10 part B adds `scf::two_electron_part`, the matrices $G^{\sigma}$ of [`RSP-EQ-001`](../formulation/gradients/orbital-response.md#rsp-eq-001) for
any symmetric matrices in the place of the spin densities, by the same contraction
without a one-electron matrix. It is `spin_fock` for $h=0$, bit for bit. The caller chooses the sums, plain or
compensated. Only shapes are tested, since the [orbital response](mp2-gradients.md#response) calls it in every step
and tests its integrals once; elements that are not finite are returned.

M9 part D adds `scf::canonicalize`, also without new mathematics: the final
in-class step of `solve` for a given symmetric operator, with its species
blocks, conjugate pairs, numbering and labels. The coupled-cluster module makes
the [semicanonical step](cc.md#reference-part-d) with it.

Its labels must form whole copies: consecutive rows from zero, inside one of the
two classes, and for every species each copy number from zero to `copies` minus
one exactly once. Species without a copy, interleaved species and any order of
the copy numbers are allowed. `whole_copies` is this test, also for callers that
have labels but need no rotation; it allocates by the number of labels, never by
a declared multiplicity. Of a `SpeciesBlock` the step uses `dimension`, `copies`
and `paired`. `offset` refers to the retained basis of the SCF and is not read;
none of them says where the orbitals of a species are in the order of energies,
which only the labels do. That the copies are equivalent and their partners
oriented alike is a precondition. A numerical failure names the `stage` given by
the caller; messages of `solve` are unchanged.

<a id="two-electron-function"></a>
### Two-electron function

M14, part B, for the [`nddo` module](nddo.md#scf). The member `two_electron` of `ScfProblem` takes the place of the array `eri`. It is empty by
default. It receives $P^{\alpha}$ and $P^{\beta}$ as views, valid during the call, and returns
`TwoElectronPart`, the matrices $F^{\sigma}-h$ of both spins. `solve` calls it once in every step.

| Point | Contract |
| --- | --- |
| Exactly one of the two | With `two_electron`, `eri` must be empty and `eri_shape` all zeros, otherwise `invalid_input`. Without it the array is checked as before, so that giving neither is refused, too |
| RHF | Gets $\tfrac12P$ twice; the first matrix is used, both are checked |
| UHF | Gets both spin densities; without $\beta$ electrons the second is a $K\times K$ matrix of zeros |
| ROHF, `spin_fock`, `two_electron_part` | `invalid_input`, and the message says that they need the array |
| Returned matrices | $K\times K$, finite and exactly symmetric, or `invalid_input`. It is raised in the step in which it happens and never becomes `not_converged` or `numerical_failure` |
| An exception of the function | Leaves `solve` unchanged |
| Energies | One- and two-electron energy and their sum with the core repulsion are added with compensation. The total is formed from the sums with their errors, so it can differ in the last digits from the sum of the three numbers of the result |
| Other checks | One-electron matrices, electron counts, options and guess as for the array |

The third start of [`nddo`](nddo.md#third-start) makes steps with [`SCF-EQ-051`](../formulation/scf/hartree-fock.md#scf-eq-051) in its own module and hands the orbitals to `solve` as a guess. `solve` has no level shift.

The path of the array has no operation more or less than before. Modules that read `eri` of a problem themselves (`posthf`,
`ci`, `cc`, `response_gradient`) test its shape and refuse an empty one.

<a id="eigenproblems-and-overlap"></a>
## Eigenproblems and overlap

Use `linalg::symmetric_eigen` (`ssyev`, `dsyev`, MPLAPACK
`Rsyev` including binary128 and MPFR), both for $S$ and for each projected
symmetric eigensystem. Clone matrices when the original is still needed;
the eigensolver overwrites its matrix. Do not use `xSYGV`: the rectangular
reduction in [`SCF-EQ-002`](../formulation/scf/hartree-fock.md#scf-eq-002)
is required before the ordinary symmetric solve. Form the residual as the
orthogonal commutator, not via an AO commutator followed by cancellation
in poorly conditioned coordinates. Form ROHF coupling products directly in
retained coordinates with the same projected $B$ and retained class densities.
Do not transform the four-index ERI tensor. Use the AO contractions of
[`SCF-EQ-001`](../formulation/scf/hartree-fock.md#scf-eq-001) with a fixed
index order ($\lambda$ varies fastest in the density contraction), filling one
triangle of each symmetric matrix and mirroring it. Symmetrize transformed
symmetric operators by triangle averaging before diagonalization.

<a id="thresholds"></a>
## Thresholds

The defaults, overlap admissibility and metric policy below were approved by
the owner on 2026-12-11.

Let $p$ be the active precision in bits and $e=\epsilon_{\mathrm{mach}}=2^{1-p}$
the spacing at one, not unit roundoff ([scalar policy](scalar-types.md)).
Thresholds are absolute, finite and strictly positive. Evaluate each power
$e^{a/b}$ as `math::exp(Real((Real(a) / Real(b)) * math::log(e)))`, where
`e` is the typed spacing and `a` and `b` are integers. Use the existing typed
real math and typed prefactors. Do not look up the rounded table entries.

| `numerics.thresholds` key | Meaning | Default |
| --- | --- | --- |
| `overlap_eigenvalue` | Dimensionless eigenvalue cutoff | $64e$ |
| `energy_change` | Absolute total-energy change in hartree | $16e^{4/5}$ |
| `orbital_gradient` | Max absolute residual entry in hartree | $8e^{3/4}$ |

| Type ($p$) | Overlap cutoff | Energy change (hartree) | Orbital gradient (hartree) |
| --- | ---: | ---: | ---: |
| binary32 (24) | 7.63e-6 | 4.63e-5 | 5.13e-5 |
| binary64 (53) | 1.42e-14 | 4.80e-12 | 1.46e-11 |
| binary128 (113) | 1.23e-32 | 1.71e-26 | 4.14e-25 |
| MPFR (256) | 1.11e-75 | 6.22e-61 | 2.14e-57 |
| MPFR (512) | 9.55e-153 | 1.39e-122 | 3.41e-115 |

Normalized AOs give a unit diagonal. The cutoff is a modest multiple of
spacing on that scale, not a condition estimate for every matrix. Fail on a
materially negative eigenvalue (below $-64e\max(1,s_{\max})$); regard smaller
negative values as nonretained. Retain only positive eigenvalues at or above
the cutoff; report a warning for any removed mode, and reject insufficient
rank. Do not silently increase the cutoff. Check $X^TSX-I$ in the working
precision: fail if the max absolute defect exceeds $8\sqrt e$. This guard
refuses metric loss rather than declaring a poorly resolved subspace sound. After it $X$ is
corrected and tested again with a much smaller limit ([metric step](#metric-step)).

The metric guard does not bound the error in the projected Fock or density.
Let $s_{\max}$ be the largest overlap eigenvalue. Even for unit diagonal, the
retained condition number can reach the order of $s_{\max}/(64e)$.

These defaults are heuristics. A small rotation about a stationary determinant
has a second-order energy cost, unlike its first-order gradient response.
This motivates different exponents but does not bound solution error by the
energy change between iterations. The reason holds for the Hartree–Fock energy only: a correlation energy
on these orbitals changes in first order with the residual ([`RSP-EQ-109`](../derivations/gradients/orbital-response.md#rsp-eq-109)). The exponents below one and the prefactors
leave room for rounding in sums and matrix products. [Part A](../verification/scf.md#scf-05-calibration)
calibrated six RHF cases and checked cutoff behavior. [Part B](../verification/scf.md#part-b-default-calibration)
and [Part C](../verification/scf.md#part-c-default-calibration) checked transfer
to UHF and ROHF without relaxing the defaults.

<a id="metric-step"></a>
### Metric step

Implemented on 2026-12-26, between M9 and M10. [Derivation](../derivations/scf/hartree-fock.md#rounding-errors-of-the-retained-frame),
[functions and limits](linear-algebra.md#metric-orthonormality),
[verification](../verification/scf.md#metric-results).

- `reduce_overlap` keeps its spectrum, cutoff, rank and its first test, every entry of
  $X^TSX-I$ at most $8\sqrt e$. Then it corrects $X$ with `orthonormalize`, target $\tau_X/2$, with symmetry
  on **and** off, and requires a defect of at most $\tau_X$ in the Frobenius norm (private function in
  [`corrected_frame.hpp`](../../modules/scf/src/corrected_frame.hpp), so that a test can give it a poor frame). The retained and
  dropped eigenvectors are returned as before. The step keeps the span, storing its result only to rounding.
- [`SCF-EQ-002`](../formulation/scf/hartree-fock.md#scf-eq-002) stays the definition of $X$.
- With symmetry on, the final test of $C^TSC-I$ uses the accurate product and $\tau_X$.
- `Blocking` gets the member `invariance`, the value $e\operatorname{cond}_{\mathrm r}$ of the
  [adaptation](symmetry.md#metric-step). Zero is the default and leaves the tests their own limits; a value that is negative, not finite
  or 1/4 or more is refused. The tests of forbidden blocks and of the commutators of projectors take the
  larger of their own limit and this one ([table](symmetry.md#metric-step)).
- **Restart.** The coordinates $X^TSC$ of the starting orbitals are formed with the accurate $SC$. The test that a copy lies in its declared species is not a
  commutator and keeps its limit $a_{2K_{\mathrm r}}\sqrt r$, though both are in one function.
- `metric_limit(ScfResult)` gives $\tau_X$ from the spectrum of a result. It returns none if the retained eigenvalues are not
  exactly those that reach the cutoff.
- Unchanged: thresholds of convergence, the limit $8\sqrt e$ for the metric and the
  span of a starting guess, and the ban on repairing a guess.

New `numerical_failure` messages, with defect and limit where they exist: "overlap reduction: metric loss after
the correction"; "overlap reduction: the retained overlap is too ill-conditioned
for a metric test in this scalar type" if $\tau_X\ge1/4$; and with symmetry on "The retained overlap is too
ill-conditioned for the symmetry tests in this scalar type" if $e\operatorname{cond}_{\mathrm r}\ge1/4$.

<a id="iteration-and-final-orbitals"></a>
## Iteration and final orbitals

Initialize from the retained core Hamiltonian eigenvectors or a validated
restart. RHF occupies the lowest $N/2$ eigenvectors; UHF occupies the lowest
$N_{\sigma}$ for each spin. The UHF core guess does not break spin symmetry.
With equal counts the two occupied spaces, physical Focks and residuals
remain equal in exact arithmetic when equal operators give the same
occupied subspace. The core guess uses one shared eigensystem. A converged
result can therefore lie on a
restricted branch even when an unrestricted determinant has lower energy.
Restart can preserve distinct spin subspaces already present in the source
output. M3 adds no other guesses.

ROHF uses aufbau for the core guess and every subsequent diagonalization of
the trial Roothaan (1960) coupling operator. In ascending eigenvalue order,
assign the lowest $N_{\beta}$ columns to closed, the next
$N_{\alpha}-N_{\beta}$ to open, and the rest to virtual. Empty classes are
legal. At a degeneracy across classes the eigensolver can return any rotation
in the degenerate space. Filling columns after such a rotation can change
the assignment and hence the density and energy. See the
[degeneracy test](../verification/scf.md#occupation-and-spin-counterexamples).
Neither aufbau nor a small commutator certifies a minimum.

1. Iteration 1 evaluates the guess determinant. Assemble its *physical*
   Fock blocks (or the single coupling operator), energy and residual;
   append one history row. Its energy change is null, so it cannot stop.
2. From iteration 2 onward compare both strict thresholds using the same
   current determinant and the prior physical energy. Stop on success.
   If at the cap without success, return `not_converged`. Otherwise store
   the current physical pair and form the next trial operator. Iteration 1
   stores history but takes a plain step; DIIS can first form a trial step
   from iteration 2. Diagonalize and occupy the trial operator as above.
3. On success diagonalize the *physical* Fock separately within each fixed
   occupation class, for each orbital set. Return the rotated columns and
   block eigenvalues in ascending order within each class. This preserves
   the accepted density to roundoff (output density and energy are from the
   accepted determinant), avoids reoccupation, and does not report DIIS
   eigenvalues. The projected full eigen-equation holds to the residual
   accuracy; the remaining off-block terms are not defined to be zero.
   For ROHF label the orbital energy convention `roothaan_1960`.

<a id="diis-proposed-numerical-test"></a>
### DIIS numerical policy

For each spin/block use the common retained coordinate frame. The combined
UHF error is the concatenation in alpha, beta order, with a single set of
coefficients for the two physical Focks. For ROHF store the physical Roothaan
operator and its spin-summed commutator. The history holds at most 8 pairs, and in types
with more than 53 bits at most 30 while the residual is below a gate
([rule and reasons](#diis-length)); evict the oldest pairs first. At iteration 2 or later,
with at least two pairs:

- Divide entries by the common largest absolute active error, without forming
  its reciprocal, once for each error and not again for each product. If all errors are zero, prune all but the newest pair and
  take a plain step. Otherwise form the Gram matrix and divide it by its
  largest diagonal. Positive common rescaling does not change the minimizer.
- Let $A$ and $b$ be the scaled bordered matrix and right-hand side of
  [`DII-EQ-002`](../formulation/scf/hartree-fock.md#dii-eq-002). Keep a copy
  of $A$ for the residual check. Use `symmetric_eigen`; reject a min/max
  absolute eigenvalue ratio at or below $64e$. This has a rounding margin
  for a matrix of order at most 31 ([below](#diis-limits)) and needs no new
  condition estimator.
  A singular Gram block alone is not a rejection. For an accepted spectrum,
  solve in the eigenbasis using the signed eigenvalues and rotate back.
- Let $z$ contain the coefficients and the multiplier. Require finite $z$,
  affine sum defect at most $8\sqrt e$, and
  $\|Az-b\|_{\infty}/(\|A\|_{\infty}\|z\|_{\infty}+\|b\|_{\infty})\le64e$.
  Here the matrix norm is the largest absolute row sum and the vector norm
  is the largest absolute entry. All residual and scale calculations must
  be finite. Assemble the trial Fock and check every entry of every block
  for finiteness before diagonalization.
- On a failed condition, affine or residual check, a nonfinite DIIS
  intermediate or trial Fock, or numerical failure of the bordered solve,
  prune the oldest pair and retry with freshly scaled history. With one
  pair left use the newest physical Fock without extrapolation. Iteration 1
  also uses the newest physical Fock. No damping or level shift is added.
  Invalid eigensolver arguments are `internal_error`. Nonfinite physical
  Focks, energies or residuals and a failed orbital eigensolve are
  `numerical_failure`, not reasons to prune DIIS history.

The bordered system for a given Gram matrix is public in
[`extrapolation.hpp`](../../modules/scf/include/mahoqc/scf/extrapolation.hpp)
(clarified in implementation (M9 part A); [contract](cc.md#neutral-interfaces)).
It owns the division by the largest diagonal, the solve and the spectrum,
affine and residual checks. The SCF caller owns the common scaling of the
errors, the Gram matrix, the limits, the trial Fock with its finiteness check
and the pruning. The largest order, 8 or 30 by type, is defined there and nowhere
else, in `largest_extrapolation<Real>()`; `extrapolate` refuses a larger one with
`internal_error`. Which limit the history of the SCF has in a step is decided in one place too,
`detail::history_limit` in [`scf.cpp`](../../modules/scf/src/scf.cpp). The solver of `cc` keeps
[its own limit](cc.md#solver) of eight.

<a id="diis-length"></a>
#### Length of the history

Until 2026-12-28 the limit was eight pairs in every type. Since then it is 30 in types with more than 53 bits by owner decision, narrowed by a [gate](#diis-decisions):

*Rule.* Let $g=8e_{64}^{3/4}=2^{-36}\approx1.46\cdot10^{-11}$ hartree, the [default threshold](#thresholds) of the
orbital gradient in binary64, whatever the type of the run. At every step the limit is

- 30 pairs, if the type has more than 53 bits, the largest residual of the current determinant is below $g$, and the threshold
  `orbital_gradient` of the run is below $g$ as well;
- 8 pairs in every other case.

After the current pair is stored, the oldest leave until the limit holds. The rule has no memory: if the residual rises above $g$ again,
the limit is eight pairs again, and up to 23 leave in one step (`diis_evicted`). A long history can then never act above the gate, and no second threshold
is needed. This is rare: it occurred in 10 of 692 examined runs, all of a set of stretched molecules made for the purpose, in which the occupation changes from step to step;
keeping the long history there instead made no difference that speaks for it ([record](../verification/scf.md#diis-gate)). A run with a threshold of $g$ or above takes the same steps, bit for bit, as before the
change, also if its energy threshold asks for steps below $g$. binary32 and binary64 have eight pairs throughout.

*Why more pairs near the solution.* There the iteration is linear in good approximation, $x\to Tx+c$, and DIIS looks for the affine
combination of the stored errors with the least norm. If the start has excited $n$ distinct modes of $T$, the errors lie in a space of dimension $n$. As long as every
step adds an independent direction and the bordered system can be solved in the type, $n+1$ pairs span this space, a combination vanishes, and the
linear iteration ends. With fewer pairs it goes on, in the runs examined with a nearly constant factor for each step, so that the number of steps grows with the digits asked
for. This is an argument for the ideal linear model and no theorem about a history from which old pairs are dropped:

- *It can fail.* For $T=\mathrm{diag}(5/4,-5/4)$ and the first error $(3,1)$ the least combination of the first two errors is the first error itself. The step
  adds no direction, the oldest pairs are pruned, and the same happens again: the iteration diverges for every limit, although $n+1=3$ and $1-T$ is regular. From $(3,2)$ it ends after three steps.
- *Fewer can be enough,* if modes lie close together or have small amplitudes: below the threshold of convergence a mode costs nothing.

[Pulay (1980)](../references/bibliography.md#pulay-1980) motivates the method in this way: pp. 395–396, Eqs. (7) and (8), write the plain iteration with the powers of its
matrix and compare DIIS with a least-squares polynomial over the spectrum. He also says there that the method is meant for high convergence and is of little use
for the first approach to it, which is the reason for a gate.
$n$ is at most the number of rotations between occupation classes. The default start mostly leaves out the rotations that the symmetry of the molecule
forbids, also with symmetry off, unless degenerate occupations or rounding break it. A start from the orbitals of a neighboring geometry, as in optimizations and frequencies, does not leave them out.

*Why not from the first step.* Far from the solution the iteration is not linear, and old errors belong to other determinants.
With 30 pairs from the first step stretched molecules ended in [another state, or not at all](../verification/scf.md#diis-gate), where eight pairs converge:
water with both bonds near 4 bohr in binary128 $2.0\cdot10^{-3}$ hartree higher and after 54 in place of 21 steps. A shorter limit from the first step is no remedy: 10, 12, 16 and 20 pairs each changed the state or failed in some of these runs.
With the gate 793 of the 794 measured runs that converge with eight pairs converge to the same state. In the one exception, two oxygen atoms 5 bohr apart, the run hops between determinants with eight pairs too and stops by chance.

*Why this gate.* It is not fitted. A run in a wide type follows the path of eight pairs in its own type down to the residual at which a run in binary64 would stop
by default; what follows are the digits that binary64 does not have. Other values were not tried. This does not mean that a wide type ends in the state
of binary64: the paths differ by rounding, which can decide between states far from the solution.

*Why it depends on the type.* A default run in binary64 has no steps below the gate, one in binary32 stops far above it.

*Gain.* Sums of the steps of eleven small molecules at a displaced geometry, from the default start / from the orbitals of the geometry before:

| Pairs | binary128 | 256 bits | 512 bits |
| --- | ---: | ---: | ---: |
| 8 | 340 / 441 | 732 / 1028 | 1400 / 2072 |
| 30 from the first step | 265 / 280 | 400 / 472 | 587 / 780 |
| 30 below the gate | 268 / 302 | 409 / 492 | 601 / 818 |

With eight pairs and 512 bits OH does not converge within the 200 steps of the default
from orbitals of a neighboring geometry; now it takes 33 ([record](../verification/scf.md#diis-history)).

*What no source gives.* The value 30 is a calibration on small molecules with
up to 24 functions, and so is the bound of 53 bits. [Pulay (1982)](../references/bibliography.md#pulay-1982), step 2 of the procedure, omits the oldest equations until
the condition is acceptable; that is the pruning above, which has not changed. How often it acts before there are 30 pairs depends on the
case; binary128 mostly converges or prunes before.
Convergence thresholds, the cap of 200 steps and the numerical conditions have not changed either.

*Convergence is no statement about the state.* A small residual shows a stationary determinant. Which one a run reaches from a given start depends on the
geometry, the thresholds, the type and the version of the program, with any length of the history.

*Memory.* $K^2$ numbers for each operator and each error, for UHF twice as many: 30 pairs are $60K^2$ numbers,
or $120K^2$ for UHF, and eight pairs 16 and $32K^2$. While a trial is formed there is a scaled copy of the errors, which makes $90K^2$ and $180K^2$, or 24 and $48K^2$; the trial itself, the Gram matrix
and the workspace of the small eigenproblem come on top. The $K^4$ integrals are more from $K=10$ or 14 on. No
memory limit of an input (`mp2`, `ci`, `cc`) counts the SCF history.

<a id="diis-limits"></a>
#### Limits for order 31

$64e$ and $8\sqrt e$ were chosen for a bordered matrix $A$ of order nine. They stay for order 31, on the ground of a [measurement](../verification/scf.md#diis-limits-measured) and not of a bound:

- *Condition.* The computed eigenvalues differed from those with 512 bits by at most about $\delta=5.4e\,\lvert\lambda\rvert_{\max}$ for order 9 and about $10e\,\lvert\lambda\rvert_{\max}$
  for larger ones. An accepted matrix has a computed eigenvalue of smallest magnitude $s>64e\,\lvert\lambda\rvert_{\max}$. If its error is no larger than $\delta$, the exact one is not zero,
  and the relative error against the exact one is at most $\delta/(s-\delta)$, for $\delta=10e\,\lvert\lambda\rvert_{\max}$ that is 10/54.
  The measurement compares eigenvalues, not the backward error of the eigensolver; general bounds of it grow with the order and are pessimistic.
- *Backward error* of the solution, a separate test: at most $8e$ was seen, for order 9 as for order 31. No solution was refused by this test or by that of the affine sum.
- *What the limits do not cover* is the rounding of the scalar products in the Gram matrix, for order nine as well. Its size depends on the errors and on the order of their elements; if exact errors
  give a singular system, the rounded Gram matrix can [pass the test](../verification/scf.md#diis-limits-measured). The coefficients then belong to a slightly different matrix, and the trial is worse than the best one: the affine sum and the finiteness are tested,
  and convergence is judged on the physical quantities of the next determinant. So this costs steps, and like every other change of a trial it can lead to another state far from the solution.

<a id="input-document-proposed-field-choices"></a>
<a id="input-document"></a>
## Input document

M4 adds the [symmetry contract](symmetry.md#c-scf-contract) to M3. Symmetry
is on by default. Use `"symmetry":{"enabled":false}` for the original M3
geometry, filling and unblocked solve. Otherwise use the projected molecule
and the retained frame of the adaptation throughout, including restart and DIIS.

Use the [version 2 input envelope](input-output-schema.md#input-document)
and [runtime invocation](runtime-model.md#executables). `method` and
`basis` are mandatory for SCF. Use the M2 `basis` object but require a single
function kind; when omitted use `spherical`, reject `both`. Use
`method: {"name":"rhf"}` (or `uhf`, `rohf`), preserving the common method
object. The other method members are:

| Key | Form | Default |
| --- | --- | --- |
| `max_iterations` | Integer at least 2; counts physical evaluations | `200` for every scalar type |
| `guess` | `{"kind":"core"}` or `{"kind":"restart","file":"previous.json"}`; a restart echo uses `record` instead of `file` | core |

A minimal named-basis input, for example:

```json
{
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"geometry": {"file": "water.xyz"}, "charge": 0, "multiplicity": 1},
  "basis": {"name": "sto-3g"},
  "method": {"name": "rhf"},
  "numerics": {"scalar_type": "binary64"}
}
```

The owner set the default iteration cap to 200 on 2026-12-11 after
[SCF-05 calibration](../verification/scf.md#scf-05-calibration). Inputs may
override it; the convergence thresholds were not changed with it, nor was the
[length of the DIIS history](#diis-length) then.

Only the three keys in [Thresholds](#thresholds) and `symmetry_distance` are permitted in
`numerics.thresholds`; use the shared decimal parsing rules. Preserve the
common `output` options; SCF always writes MO coefficients and densities as
side-cars, even when smaller than `inline_limit`.

<a id="restart-proposed-field-choices"></a>
### Restart

A `file` restart reads a successful version-3 `mahoqc-scf` output. Resolve
`file` from the new input directory. Keep the source JSON at the root of
its original input layout: resolve its `input.output.directory` from the
source JSON's parent directory. Use only the source's final coefficient
blocks, their occupations and the context below. Do not follow any source
input file references, including its guess. Its geometry must be inline.

The `record` form is the self-contained restart used in the input echo.
It has exactly these members, derived as shown for a `file` restart:

| Member | Content and source |
| --- | --- |
| `method` | Method name from `input.method.name` |
| `symmetry` | [M4 restart context](symmetry.md#restart-and-failure-paths); only `enabled:false` when disabled |
| `atoms` | Ordered objects with `atomic_number` and `position`, a three-element array quantity in bohr, resolved from the inline `input.system.geometry` |
| `n_alpha`, `n_beta` | Integers from the source system's charge, multiplicity and atom identities, checked against the occupations |
| `scalar_type` | The source `provenance.scalar_type` object |
| `basis` | The source `results.basis` in the [M2 result format](integrals.md#the-executable-mahoqc-integrals), including its ordered `shells`, `function_kinds`, and `data.sha256` (`data` is null for inline shells) |
| `inline_shells` | The source `input.basis.shells` for inline bases; null for named bases. Each shell has `atom`, `angular_momentum`, `exponents` and `coefficients` as in M2 input. Coefficients refer to normalized primitives, not normalized contractions. |
| `orbitals` | `spatial` for RHF/ROHF or `alpha` and `beta` for UHF. Each block contains exactly `occupations` and the `coefficients` side-car descriptor from `results.orbitals`, with `file` replaced by the local copy's filename on echo. |

Compare atom identities and bohr positions, the resolved basis record and
data-file digest, and the scalar type (including MPFR precision). Compare
parsed values in the working type, not decimal spellings or JSON member
order. Compare inline shell values as well: the M2 shell list alone records
structure, not inline exponents and coefficients. Verify that a named
basis's digest agrees with the source basis provenance and with the data
verified for this run. Require the same method and spin counts;
run controls may change. There is no basis projection or type conversion.

Check the [descriptor and encoding](side-car-format.md#reading): plain file
name, `dimensionless`, `complex: false`, `symmetry: none`, matching
`element_type` and, for MPFR only, `precision_bits`. IEEE arrays require
`byte_order: little`; MPFR text has no byte order field. Check shape
`[ao_count, source_retained_count]`, matching lengths and legal occupation
patterns for every block, payload length, SHA-256 and finite values. For a
`file` restart the source retained count is `results.orthogonalization.retained_count`;
for a `record` it is the common length of the occupation lists. Unoccupied
columns are not used by the solver.

For each block of starting occupied AO columns $C_{\mathrm{occ}}$, require
$C_{\mathrm{occ}}^T S C_{\mathrm{occ}}-I$ to have max absolute entry at most
$8\sqrt e$. An empty block passes. Require the occupied columns to lie in
the current retained span to the same tolerance: for each occupied column
$c$, compare $\|c-U_{\mathrm r}U_{\mathrm r}^Tc\|_2/\|c\|_2$ to $8\sqrt e$,
where $U_{\mathrm r}$ holds the retained overlap eigenvectors. A failed or
nonfinite check is an input error. Do not repair or reorthonormalize the
orbitals. For accepted columns use $X^TSC_{\mathrm{occ}}$ as their coordinates
in the retained frame. In ROHF check the closed and open columns together.
Build new physical quantities and start a new history.

<a id="replay-from-the-new-output"></a>
#### Replay from the new output

Before emitting success, copy the verified starting coefficient side-car
bytes into this run's `output.directory` as `guess_coefficients_spatial`
or `guess_coefficients_alpha` and `guess_coefficients_beta` (quantity names
under the normal prefix and extension rules). Echo `method.guess` as
`{"kind":"restart","record":{...}}`, with descriptors for these copies and
their SHA-256 digests. In the `record` form read the files from this run's
`output.directory`; re-archive them on success. The copies are not the final
orbitals and do not refer to the source run. Preserve the common echo
contract. Keep the success JSON with its side-cars when archiving. When
extracting the echo beside the side-cars in a relocated directory, set
`output.directory` to `.` if needed; this changes only the file layout.
The replay uses the same verified named-basis data and numerical context
as the original run, under the common provenance rules.

For example, run RHF water twice in sibling directories `first` and `second`,
with `output.directory` set to `.` in both and prefixes `first` and `second`.
Save stdout as `first/result.json` and `second/result.json`, respectively.
The second input uses `{"kind":"restart","file":"../first/result.json"}`.
The second output echoes a `record` pointing to
`second.guess_coefficients_spatial.bin`, a byte-for-byte copy of
`first.coefficients_spatial.bin` with the same digest. The second run's final
coefficients have the separate name `second.coefficients_spatial.bin`.
Remove the first archive and extract the second result's `input` into
`second/replay.json`. Running that input with the same context repeats the
second calculation without opening anything in `first`.

<a id="output-document-proposed-field-choices"></a>
## Output document

Use the common version-3 success/error envelopes and provenance, including
actual thresholds at top level. Success `results` contains:

| Member | Value |
| --- | --- |
| `energy` | `total`, `one_electron`, `two_electron`, `nuclear_repulsion`, scalar quantities in hartree |
| `symmetry` | [Detected and working groups, allocation and descent](symmetry.md#output) |
| `orbitals` | `spatial` for RHF/ROHF, `alpha` and `beta` for UHF; each has `energies`, `occupations`, `coefficients`, `labels` (null off); ROHF adds `orbital_energy_convention` beside `spatial` |
| `densities` | `total` for every method; also `alpha` and `beta` for UHF/ROHF |
| `electron_counts` | Integer members `n_alpha`, `n_beta` from the validated system |
| `spin_squared` | Scalar quantity with unit `dimensionless` for UHF/ROHF; absent for RHF |
| `iterations` | Inline rows: `iteration`, `total_energy`, `energy_change`, `max_residual`, `diis_vectors`, `diis_evicted`, `diis_pruned` |
| `orthogonalization` | `ao_count`, `retained_count`, `dropped_count`, `overlap_eigenvalues` (ascending), `cutoff`; dimensionless values where applicable |
| `basis` | Resolved M2 basis record for the selected kind, as specified under [restart](#restart-proposed-field-choices) |

Each iteration records scalar quantities in hartree for total energy, signed
change (current minus previous, `null` on iteration 1) and maximum residual.
Only the convergence test takes the absolute value of the change. For the
outgoing step, `diis_evicted` counts pairs removed to enforce the size cap;
`diis_pruned` counts pairs removed by retry or zero-error fallback.
`diis_vectors` counts pairs remaining after both operations, including one
for a plain step. All three are zero when there is no outgoing step.

`energies` is an inline quantity in hartree of shape `[retained_count]`;
`occupations` is an inline integer list with one entry per column, $0/2$ for
RHF, $0/1$ per UHF block, and $0/1/2$ for ROHF. Closed precedes open precedes
virtual. Overlap eigenvalues are an inline list. Coefficients have shape
`[ao_count, retained_count]` and density matrices `[ao_count, ao_count]`:
AO row varies fastest. Spin blocks are separate named quantities, not a
third tensor index. Use `dimensionless`, `complex: false`, `symmetry: none`,
and the existing [side-car descriptor and encoding](side-car-format.md)
(including its multiple-precision text format). Quantity names for files are
`coefficients_spatial`, `coefficients_alpha`, `coefficients_beta`, and
`density_total`, `density_alpha`, `density_beta`, as applicable. Record
constants and numerical context in the common provenance/run fields.

These binary128 success fragments show an energy quantity, the first row
and a final row (decimal strings shortened for readability). Use the
[scalar output format](scalar-types.md#output) for full precision. MPFR
uses decimal strings in JSON too. Counts and occupations are JSON integers
for all types. Binary64 and binary32 real quantities use JSON numbers.

```json
{
  "energy": {"total": {"value":"-1.1","unit":"hartree"}},
  "iterations": [
    {"iteration":1,"total_energy":{"value":"-1.0","unit":"hartree"},
     "energy_change":null,"max_residual":{"value":"0.01","unit":"hartree"},
     "diis_vectors":1,"diis_evicted":0,"diis_pruned":0},
    {"iteration":10,"total_energy":{"value":"-1.1","unit":"hartree"},
     "energy_change":{"value":"-1e-27","unit":"hartree"},
     "max_residual":{"value":"1e-26","unit":"hartree"},
     "diis_vectors":0,"diis_evicted":0,"diis_pruned":0}
  ]
}
```

For an outgoing step in binary64 that appends to eight stored pairs, evicts one, and
prunes two before a successful solve, the counts are `diis_vectors: 6`,
`diis_evicted: 1`, `diis_pruned: 2`.

<a id="validation-order-and-errors-proposed-mappings"></a>
### Validation order and errors

After the common envelope and numerical-context checks, validate the system
before interpreting the method. Within each stage follow the existing module
rules; stop at the first error.

**Clarified in implementation, M3 part A:** The common reader checks the
kinds of `method`, `basis` and `numerics`, and the allowed names in
`numerics.thresholds`, as envelope checks before stages 1–7. These stages
order checks of the contents. The executable declares its allowed threshold
names; the common reader checks their values as positive finite decimals
in stage 2. The other executables accept no input thresholds, as before.

**Clarified in implementation, M3 part A:** Stage 2 checks `method.name`
first. Unknown names return `invalid_input` at `method.name`.

**Clarified in implementation, M3 part B:** Before part C, stage 2 accepted
`uhf` and returned `unsupported` for `rohf` at `method.name` with
`available from M3 part C`, before checking ROHF options or threshold
values. Internally the UHF DIIS pair uses adjacent column-major square
blocks, alpha then beta, for both the projected Focks and errors. This
is a storage choice and does not mix corresponding entries across spins.

**Clarified in implementation, M3 part C:** Stage 2 accepts `rhf`, `uhf`,
and `rohf` with the same method options. The primary typed orbital fields
hold the shared spatial coefficients and Roothaan orbital energies for ROHF;
the optional `restricted_open` record carries the two spin densities and the
spin diagnostic. A spatial restart supplies the occupied columns in closed,
then open order, without a separate beta block. The JSON convention label
is the string `"roothaan_1960"`.

| Condition | Error kind and location |
| --- | --- |
| 1. [System](system.md#validation-and-errors): geometry and electron count $N$, positive multiplicity $\mathcal M$, $\mathcal M-1\le N$, and equal parity of $\mathcal M-1$ and $N$ | `invalid_input` at the offending system key; `io_failure` for unreadable geometry |
| 2. Method name, options and thresholds; RHF requires $\mathcal M=1$ | `invalid_input` at the offending key (`system.multiplicity` for the RHF rule) |
| 3. Basis and integral preparation: require `basis` and one function kind | `invalid_input` for missing/malformed input or `both`; otherwise existing M2 basis/integral errors |
| 4. Overlap reduction: materially negative spectrum, metric loss or eigensolve breakdown | `numerical_failure`, null location |
| 4. Zero retained rank or $N_{\alpha}$ exceeds rank | `invalid_input` at `basis`, with rank and required count |
| 4. Small/null overlap mode but occupations fit | Success may continue; warning with the number dropped |
| 5. Restart context, payload and occupied-orbital checks | `invalid_input` at `method.guess.file` or `method.guess.record` for incompatible or corrupt input; `io_failure` at that key for unreadable files |
| 6. Nonfinite physical quantity or failed physical eigensolve | `numerical_failure`, null location, with stage/iteration in the message |
| 6. Iteration cap exhausted | `not_converged`, null location, with iteration count, last energy change and residual in the message |
| 7. Cannot write an output side-car | `io_failure` at `output.directory` |

For odd $N$, a singlet fails the system parity rule even for RHF. A valid
odd-electron doublet passes the system rules and then fails the RHF rule.
An even-electron doublet fails parity for both UHF and ROHF.

Example `error` objects (in the common error envelope):

```json
{"kind":"invalid_input","location":"method.guess.file","message":"Restart coefficient checksum does not match"}
```

```json
{"kind":"not_converged","location":null,"message":"SCF did not converge after 2 iterations: energy change -0.001 hartree, residual 0.02 hartree"}
```

Use the existing error document without partial results or success side-cars
for nonconvergence. Use the runtime rules for unsupported types and back-end
errors. The executable emits JSON only on stdout.

<a id="reproducibility-and-deferred-work"></a>
## Reproducibility and deferred work

Use serial MahoQC contraction order and the fixed frame
throughout each run. Follow the [runtime reproducibility limits](runtime-model.md#reproducibility)
and record backend, precision, threads and input/data identities. Report
backend eigenvector signs and rotations as returned: compare densities or
subspace projectors, not individual vectors in degenerate classes. At a
cross-class degeneracy the selected determinant may depend on the eigenbasis;
no bitwise agreement across back ends or guarantees about branch selection.

Deferred by the owner: stability analysis, level shift,
fractional occupation, second-order SCF, packed ERIs, and direct SCF.
Point-group symmetry is milestone M4 (owner decision of 2026-12-12).
Overlap-based occupation tracking is also deferred by the owner. Complex
orbitals, SCF damping, and restart across methods or bases were deferred
beyond M3 by the owner on 2026-12-11.

<a id="proposed-decisions"></a>
## Owner decisions

The real-only domain, API names and ownership, overlap failure and metric
checks, cutoff equality, scalar defaults, contraction order and symmetric
solve, shared UHF coefficients and norm, DIIS scaling/conditioning/fallback,
final in-class reporting, single basis selector, JSON names/placement and
errors, restart layout, same-context restrictions, archival and retained-span
checks, and reproducibility limits were approved by the owner on 2026-12-11.
The cap of 200 was decided earlier (see [Input document](#input-document)).

<a id="diis-decisions"></a>
On 2026-12-28 the owner raised the limit of the DIIS history from 8 to
[30 pairs in types with more than 53 bits](#diis-length); binary32 and binary64 keep 8 and all their bits.
The gate below which the 30 pairs hold narrows this decision. Claude Opus 5.6, which directs the work, proposed it after the review, and the judge of the change added it
after [measurements](../verification/scf.md#diis-gate). The owner accepted it on
2026-12-29, with the [one case](../verification/scf.md#diis-gate) of the
measurements that no longer converges.
Verification choices and precision budgets are recorded in the
[verification decisions](../verification/scf.md#proposed-decisions).
