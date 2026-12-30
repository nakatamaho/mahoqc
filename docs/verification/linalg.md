# Verification of `linalg`

Status: M0; the [metric step](#metric-step) and the [linear solver](#solver-results) of M10 have their own sections at the end. This record covers the operations `multiply` and `symmetric_eigen`
and the containers of [`linalg`](../../modules/linalg), specified in
[`linear-algebra.md`](../design/linear-algebra.md). `linalg` implements no
MahoQC equation; it validates arguments and calls BLAS, LAPACK, or MPLAPACK.
What is verified is therefore implementation correctness: that the arguments
reach the back end as intended and that results come back in the working
precision. The numerical algorithms of the back ends are not MahoQC's and are
not verified here beyond the oracles below.

## Oracles

Every expected value in the tests is known independently of any linear-algebra
library. No result is compared with another solver.

### Exact integer products

[`test_multiply.cpp`](../../modules/linalg/tests/test_multiply.cpp) multiplies
matrices of small integers whose products and partial sums are integers of
magnitude far below $2^{24}$. Such values are exact in binary32 and in every
wider type, whatever the order of summation and whether or not the back end
fuses a multiplication and an addition, so the comparisons are exact. The
expected values are worked out by hand in the comments of the test. Cases:

- the four transpose combinations, on whole matrices and on blocks of matrices
  whose leading dimensions are pairwise distinct (5 for `left`, 7 for `right`,
  6 for `result`), so that passing one leading dimension in place of another
  changes the result; the elements of `result`'s storage outside the block are
  checked to be unchanged;
- `alpha` and `beta` other than 0 and 1, `alpha = 0`, and `beta = 0` with NaN
  in `result`, which must not propagate because `result` is then not read;
- $k = 0$, where `result` becomes `beta * result`, and $m = 0$ or $n = 0$;
- `alpha` or `beta` given as an element of `result`, for $k = 0$ and $k > 0$;
  the expected values follow from the values on entry;
- the lower-triangular matrix $L$ of ones of order 7, for which
  $(L L^{T})_{ij} = \min(i, j) + 1$ with indices from zero.

### Closed-form spectra

[`test_symmetric_eigen.cpp`](../../modules/linalg/tests/test_symmetric_eigen.cpp)
uses matrices whose eigenvalues are known in closed form:

- a diagonal matrix, whose eigenvalues are its diagonal elements and whose
  eigenvectors are unit vectors;
- the matrix with 2 on the diagonal and 1 off it, of order 2, with eigenvalues
  1 and 3 and eigenvectors $(1, -1)/\sqrt{2}$ and $(1, 1)/\sqrt{2}$;
- the tridiagonal matrix of order $n = 10$ with 2 on the diagonal and $-1$
  beside it, with eigenvalues $2 - 2\cos(k\pi/(n+1))$ for $k = 1, \ldots, n$.
  Substituting the vector with components $\sin(jk\pi/(n+1))$,
  $j = 1, \ldots, n$, into the eigenvalue equation and using
  $\sin(a - b) + \sin(a + b) = 2 \sin a \cos b$ confirms each pair; the
  boundary rows hold because the sine vanishes at $j = 0$ and $j = n + 1$.

Each decomposition is checked through the eigenvalue error, the residual
$A V - V \Lambda$, and the departure of $V^{T} V$ from the identity. The
tridiagonal matrix is also used as a block of a larger matrix, with leading
dimension 13, and the elements outside the block are checked to be unchanged.

### Working precision

For `mpfr` at 256 bits, results must carry more precision than binary64 holds:
the product $(1 + 2^{-100})^{2}$ must equal $1 + 2^{-99} + 2^{-200}$ exactly, and
the eigenvalue errors of the tridiagonal matrix must be below
$\epsilon_{64}^{3}$, about $10^{-47}$, where $\epsilon_{64}$ is the machine
epsilon of binary64. A result that passed through binary64 fails both checks.

### Error paths and properties

The tests also check: every precondition of the operations and containers;
the rejection of an `mpfr` value of another precision in debug builds,
including for $k = 0$ and empty results; `numerical_failure` for a matrix with
an infinite element (status zero from the back end, NaN eigenvalues) and with a
NaN element (positive status); the precision of the elements of new containers,
of `Vec3` built from values of lower precision, and of clones; the limits on
the number of elements; and, in
[`test_backend_control.cpp`](../../modules/linalg/tests/test_backend_control.cpp),
that `set_backend_threads(1)` overrides `OPENBLAS_NUM_THREADS=8` and that no
thread is created by the operations afterwards.

The thread count is read from `/proc/self/task` and is checked on Linux only.
OpenBLAS creates its threads when it is loaded, so this check shows that no
further thread is created; that the existing threads stay idle is shown only by
`backend_threads()` returning 1.

## Tolerance rule

Products are compared exactly. The eigensolver checks use floating-point
comparison tolerances derived from backward stability: the computed
eigenvalues of a symmetric $n \times n$ matrix $A$ are taken to be the exact
eigenvalues of $A + E$ with $\lVert E \rVert_{2} \le p(n)\, u \lVert A \rVert_{2}$,
where $u = \epsilon/2$ is the unit roundoff of the type and $p(n)$ a modestly
growing function of $n$. By Weyl's inequality each eigenvalue is then in error
by at most $\lVert E \rVert_{2}$; the residual and the departure from
orthonormality are bounded in the same form, and an eigenvector whose
eigenvalue is separated from the others by a gap $g$ is in error by an angle of
at most $\lVert E \rVert_{2}/g$.

**Assumption of the test design.** The bound on $p(n)$ is not given by the
analysis; the tests assume $p(n) \le 16 n$. This yields:

| Quantity | Tolerance |
| --- | --- |
| eigenvalue error, residual element | $8 n \epsilon \lVert A \rVert$ |
| element of $V^{T} V - I$ | $8 n \epsilon$ |
| eigenvector component | $16 n \epsilon \lVert A \rVert / g$ |

$\lVert A \rVert_{2}$ is bounded by the largest absolute row sum, exact for
these integer matrices. Where the expected eigenvalue is itself computed with
`cos` and $\pi$, $16 \epsilon$ is added for its error. For the orders used,
$n \le 10$, the bound is at most $80 \epsilon \lVert A \rVert$, which still
rejects a result computed in a lower precision. The details are stated at the
top of the test file.

## Builds

Each test runs for every real type enabled in the build, once with
`OPENBLAS_NUM_THREADS=1` and once in a hostile environment that sets the
environment variables of gmpfrxx_mkII, `OPENBLAS_NUM_THREADS=8`, and the C
locale `de_DE.UTF-8`, as described in [`README.md`](README.md#hostile-environment);
that run is skipped when the locale is not installed. Checks that
depend on the build, such as index checks and the `mpfr` precision checks of
debug builds, are compiled only where they apply.

## Not covered

- Matrices of large order, and matrices with clustered or repeated
  eigenvalues other than the diagonal case.
- The thread-count check outside Linux.
- Libraries other than OpenBLAS.

<a id="metric-step"></a>
## Metric step: plan (2026-12-26)

For the [functions](../design/linear-algebra.md#metric-orthonormality), written before the code ([results](#metric-results)). With them `linalg` implements MahoQC equations for the first time:
[`SCF-EQ-006`](../formulation/scf/hartree-fock.md#scf-eq-006) and
[`SCF-EQ-104`](../derivations/scf/hartree-fock.md#scf-eq-104).

- **Oracle.** Expected sums and defects are worked out by hand or in exact rational arithmetic from the stored numbers.
- **Accurate product:** the [weak orbital](scf.md#metric-fixtures); sums that a loop in index order loses completely; both orders of size in one addition; the five terms of
  [`SCF-EQ-110`](../derivations/scf/hartree-fock.md#scf-eq-110), which give zero and show that the
  result is not correctly rounded; rectangular shapes, leading dimensions, empty dimensions.
- **Correction:** a frame that needs one step and one that needs two; a step at the level of rounding that would
  make the result worse, and a tie: the input is kept; a defect that is not finite.
- **Norm:** entries whose squares leave the range.
- **Limits:** both sides of the change from $a_K$ to $8e\operatorname{cond}_{\mathrm r}^{1/2}$; $n<K$, $n=K$ and one function; repeated eigenvalues, all equal included.
  No limit for an empty spectrum, $n=0$, $n<0$ and $n>K$; for a retained zero or negative value; for descending, NaN and
  infinite ones in retained and dropped places; for a limit of exactly 1/4; and for $Ke\ge1$, where the formula of $a_K$ would give a negative number (binary32, spectra of $2^{23}$
  and $2^{23}+2$ ones, 32 MiB). A dropped zero or negative value is allowed.
- **Mutations:** product error dropped, sum error dropped, second sum not added, ordinary loop in the step or in the test, $Ke\ge1$ not tested first,
  factor and sign of the step, second step always or never, worse step kept, each term and factor of the limits.

<a id="metric-results"></a>
## Metric step: results (2026-12-26)

[`test_metric.cpp`](../../modules/linalg/tests/test_metric.cpp), CTest `linalg-metric` and `linalg-metric-hostile-environment`, every enabled type; below 1 s in Release and 7 s with sanitizers under load.

| Planned | Result |
| --- | --- |
| Accurate product | Exact results for the error of a product, of a sum in both orders of size, and zero for the five terms of [`SCF-EQ-110`](../derivations/scf/hartree-fock.md#scf-eq-110); blocks of larger matrices, empty shapes |
| Weak orbital | Measured defect below $444e$, the bound of [`SCF-EQ-113`](../derivations/scf/hartree-fock.md#scf-eq-113) for this frame, with the limit $2365e$. The written loop measures more than 2.5 times the limit |
| Number of steps | $S=1$, $x=1+2^{-6}$: the exact result of one step, whatever the target above it; a second step below it |
| Correction | A mixed frame that is off by $e^{1/4}$ needs both steps and ends below $2e\operatorname{cond}_{\mathrm r}^{1/2}$; the update is formed first and subtracted once, bit for bit |
| Worse step, tie | 198 normalizations $1/\sqrt n$: steps that make the result worse and steps that change it without gain both occur in every type; the input is kept |
| Norm | Squares out of range; an element, and a norm of finite elements, that are not finite |
| Limits | Both sides of every change; $K$ with and the condition number without the dropped values; exactly 1/4 refused; malformed spectra give none; binary32 spectra of $2^{23}$ and $2^{23}+2$ ones |

[Mutations](scf.md#metric-mutations) of the product, the correction, the norm and the limits are all found here.

<a id="solver-results"></a>
## Linear solver for symmetric systems: results (2026-12-27)

M10, part B, step 1. The [solver](../design/linear-algebra.md#symmetric-solver) is implemented as designed; the points that the design had left open are entered in its tables. The plan is [with part B](mp2-gradients.md#solver-tests). Written by an AI agent, reviewed by a second and corrected after a judgement by a third, all on 2026-12-27; accepted by the owner on 2026-12-30. No program called the solver at this step, and no existing source file of `linalg` changed: the object files of the library that existed before are equal byte for byte in both Release builds.

**Budget.** Largest share of $64nke\,\operatorname{cond}(A)\operatorname{cond}(M)\max|z_k|$, over every element of every step; 1 is the limit.

| Steps | binary32 | binary64 | binary128 | 256 bits |
| --- | ---: | ---: | ---: | ---: |
| 12 systems, all steps | 0.20 | 0.18 | 0.072 | 0.13 |
| `positive-24-weighted`, `indefinite-24-weighted`, steps 1 to 16 | 7.3e-4 | 4.1e-4 | 2.5e-3 | 2.8e-3 |
| `positive-24-weighted`, steps 17 to 24 | 1.4e-3 | **6.2** | **8.9** | **1.4** |
| `indefinite-24-weighted`, steps 17 to 24 | 0.83 | **1.4e3** | **8.9e3** | **9.7e3** |

<a id="solver-late-steps"></a>
**Budget of the late steps: missed.** `positive-24-weighted` and `indefinite-24-weighted` have 24 different eigenvalues of $A$, a preconditioner, and a product of condition numbers of 96 and 48. In binary32 every step is within the budget. In the wider types the first misses are at steps 23, 23 and 24 (positive) and 21, 20 and 20 (indefinite), in the order of the table. This is a miss of the planned budget and is recorded as one. The budget is **not** changed.

*Cause: the loss of orthogonality of the Lanczos vectors*, which the [formulation](../formulation/linalg/minimum-residuals.md#mnr-eq-005) names. It grows quickly once a Ritz value has converged, and a budget linear in $k$ does not contain that. Three agents looked at it separately; largest share of the late steps for the positive and the indefinite system:

| Evidence | Positive | Indefinite |
| --- | ---: | ---: |
| The recursion written again in Python with 53 bits (author; reviewer) | 5; 11 | 7e3; 7e3 |
| The same with every Lanczos vector made orthogonal again to all earlier ones (reviewer) | 1.5e-6 | 4.8e-6 |
| The C++ solver itself with this one change, in a scratch copy, largest over four types (judge) | 5.4e-6 | 9.5e-6 |
| Exact steps of data changed at random by a relative $e/2$, ten trials (reviewer) | 8.7e-7 | 2.2e-6 |

- With the orthogonality restored the C++ solver passes the whole test under the original budget in all types without any exception. The reviewer also computed the steps of the two systems again from the matrices alone, in fractions by another way, and found the file right to its last digits.
- The steps are well conditioned: to first order a relative change of the data by $\eta$ changes $z_k$, $k=17,\ldots,24$, by at most $35\eta$ and $69\eta$ of its largest element (reviewer; derivatives at 115 digits, no certified bound).
- This explains the miss. It does not exclude by logic that a further, smaller fault hides behind it. For that there is a **control** under the original budget: `exact-vectors-24` and `exact-vectors-24-weighted`, whose Lanczos vectors are $d_ke_k$ with powers of two $d_k$ and are found without rounding in every type (derived and checked in the [generator](../../tools/reference/symmetric-solver-test-values.py), tested in the run). There only the rotations and the updates round, and the largest share is 5.9e-5, and 8.0e-6 for the late steps. In the first of them every single update of the steps 17 to 24 is larger than the budget, also in binary32, so that a missing one is found.
- *Exception in the test:* steps 17 to 24 of these two systems by name, in the types wider than binary32. They are printed and not checked; the end of both systems is tested by the residual. Every other system and type, also a new one, has the full check.
- To make the vectors orthogonal again in the library would be another method, with all vectors kept.

**Decision of the owner, 2026-12-27:** the exception is accepted for these two systems by name; the budget stays and the miss stays on record. A response that converges is accepted by its recomputed residual, on which the miss has no influence: both systems are solved in one cycle.

**Tests.**

| CTest | Content |
| --- | --- |
| [`linalg-symmetric_solver`](../../modules/linalg/tests/test_symmetric_solver.cpp) and its hostile environment, every enabled type | *Steps:* 14 regular systems of order 2 to 60, one of them with a start that is not zero, one with a step that is exactly zero and the two controls. *Row 3* next to one half and at both ends of the range, with $11z=7t$ and $11z=8t$ for the smallest number $t$. *Ends:* the same and five singular solvable systems of order 3 to 60, solved; one without a solution. *Table:* the list with row 0 in front, and runs with planted residuals for every combination. *Estimate* at the threshold and one number below. *New cycle, cut, range, numbers that are not finite, contract, exceptions of the caller, observations* as planned, each limit on both sides. A Ritz value that is not finite is made at step 2, at the limit and before it; at step 1 it cannot occur, as it is $\alpha_1$ |
| `linalg-symmetric_solver-reference` | The [generator](../../tools/reference/symmetric-solver-test-values.py) of the exact steps computes its [file](../../modules/linalg/tests/data/symmetric-solver.txt) again |

- *Independence.* The generator finds each step from its definition as a least-squares problem in fractions, by making the images orthogonal to all earlier ones; it has no recursion of three terms and no rotation. It compares its steps with the normal equations of the [exact program](../../tools/symbolic/verify_minimum_residuals.py), for the systems with a chosen spectrum the first four. All other expected values are worked out by hand from tridiagonal matrices, which are their own Lanczos matrix.
- *Scaling.* $A$, $y$, both and $M^{-1}$ are scaled by $10^{\pm30}$, $10^{\pm200}$, $10^{\pm4000}$ and $10^{\pm100000}$ in the four types. $M^{-1}$ and $y$ scaled in the same direction are left out: $\beta_1$ itself is then beyond the range of binary32 and binary128, and the outcome is `invalid_arithmetic`.
- *End of the solvable systems.* All are solved in one cycle, after at most two times the exact number of steps. For the regular ones the error is within $2n\tau\operatorname{cond}/\max|a_{ij}|$ with the threshold $\tau$; no such statement holds for the singular ones.
- In every run that is not a fault the residual equals the test's own $\max|y-Az|$ bit for bit, and products = steps + residual checks.

**Runs**, selected by name (`linalg-*`, `symbolic-minimum-residuals`, `scalar-rules`, `compile-flags`, `basis-data-environment`); no whole suite and no `regression:*`:

| Build | Passed | `linalg-symmetric_solver` |
| --- | --- | ---: |
| GCC Debug with sanitizers, binary32 and binary64 | 17 of 17 | 1 s |
| Clang Release, binary32 and binary64 | 17 of 17 | below 0.1 s |
| GCC Debug with sanitizers, all types | 17 of 17 | 14 s |
| GCC Release, all types | 17 of 17 | 2 s |

The generator needs 9 to 10 s. No warning, no skipped test. The tests of `linalg` pass with the kernels Haswell, Zen, Sandybridge and Nehalem in both Release builds.

<a id="solver-mutations"></a>
**Mutations.** 127 faults, one at a time in scratch copies, GCC with all types; 110 are found, among them every fault of the [plan](mp2-gradients.md#mutations-b) for the solver, taken apart into 18, and all eight of the reviewer. Every run ends by itself, with failed checks, an exception that ends the test program, or both; no test reads outside a vector.

For the 17 others no difference was observed in any test. That is no proof, and the tested lines stay in the code:

- *The next lines do the same* (5). `closed` as an end of its own, since the estimate is then zero; $s_k$ in a closed space, which nothing uses afterwards; $\beta$, $p_0$ and $d_0$ of a new cycle, whose factors are zero.
- *Another test of the same step refused the number* (9), for every input tried: $u^{T}M^{-1}u$ negative, zero or not finite; $M^{-1}u$; the product and $\alpha$, one or both; the cut, $\varepsilon$, $\delta$ and $\bar\gamma$ together; $d$. For the last group it does not follow in general, as a step that is left out does not reach the later tests.
- *No input is known that reaches it with a working eigensolver* (2): the gate, $u_k$ and $\beta_{k+1}|u_k|$ not finite after finite Ritz values.
- *$\beta_{k+1}$ of a closed space taken as zero in the second flag* (1): in exact arithmetic it is at most the gate; at the boundary with rounding this is not shown.

Tests added after a fault had passed: by the author for the estimate at the threshold, $s$ for $s^2$ and the wrong sign in it, the step number and $T_k$ of a new cycle, $\beta_1$ and $q_1$ not finite, a sum in the gate, and shifted elements of $T_k$; after the review for a late update that is missing at the last step, and for an empty product that is refused only with unknowns. The review also found, without a mutation, that a rounded half of $s_{\mathrm{before}}$ gave `not_converged` for `no_progress` at the bottom of the range; corrected, with a test in every type.

<a id="solver-behaviour"></a>
**Behaviour of the solver.** [`linalg_measure_symmetric_solver`](../../modules/linalg/tests/measure_symmetric_solver.cpp), GCC with all types and optimization: $A=Q\Lambda Q^{T}$ with random $Q$, formed in the working type, so that "singular" is nominal: the zero eigenvalues are zero up to rounding. $M=1$, $y=Ax$ with random $x$ in $[-1,1]$, five systems for each line with the seeds $1000n$ to $1000n+4$. Recorded; **no limit is set**. The unit of the residual is $\nu=e(\max_i\sum_j|a_{ij}|\max|x|+\max|y|)$, about one rounding of the product. Threshold $n\nu$, resolution zero, limit $10n$ steps.

Fewest and most steps; largest error of an element of $z$, over $\max|x|$:

| Spectrum | $n$ | binary32 | binary64 | binary128 | 256 bits |
| --- | ---: | ---: | ---: | ---: | ---: |
| definite, 1 to 100 | 10 | 10–14; 2e-5 | 10–15; 1e-14 | 11–14; 1e-32 | 10–15; 1e-75 |
| definite, 1 to 100 | 20 | 19–22; 3e-4 | 25–26; 1e-14 | 24–26; 2e-32 | 24–26; 7e-76 |
| definite, 1 to 100 | 50 | 27–32; 2e-3 | 58–70; 2e-12 | 64–71; 1e-31 | 63–70; 7e-75 |
| definite, 1 to 100 | 100 | 32–37; 4e-3 | 95–99; 6e-12 | 139–156; 2e-31 | 129–141; 2e-74 |
| definite, 1 to 100 | 200 | 33–34; 1e-2 | 115–118; 2e-11 | 230–243; 1e-29 | 269–284; 2e-74 |
| definite, one at 1e-4 | 10 | 9–12; 4e-1 | 16–19; 7e-11 | 15–19; 1e-28 | 15–19; 9e-72 |
| definite, one at 1e-4 | 20 | 19–22; 4e-1 | 28–32; 6e-11 | 26–29; 4e-29 | 26–31; 8e-72 |
| definite, one at 1e-4 | 50 | 27–32; 1 | 72–81; 6e-10 | 67–77; 3e-28 | 64–73; 1e-71 |
| definite, one at 1e-4 | 100 | 32–37; 4e-1 | 125–130; 8e-11 | 147–160; 1e-28 | 134–146; 1e-71 |
| definite, one at 1e-4 | 200 | 33–34; 5e-1 | 156–161; 1e-10 | 254–272; 1e-28 | 274–286; 2e-71 |
| indefinite, 1 to 100 | 10 | 15–17; 3e-5 | 13–16; 3e-14 | 13–16; 2e-32 | 15–16; 2e-75 |
| indefinite, 1 to 100 | 20 | 29–39; 3e-4 | 28–33; 2e-13 | 27–32; 2e-31 | 27–32; 1e-74 |
| indefinite, 1 to 100 | 50 | 103–126; 9e-4 | 90–110; 8e-13 | 78–91; 7e-31 | 73–82; 4e-74 |
| indefinite, 1 to 100 | 100 | 224–269; 5e-3 | 285–317; 6e-12 | 201–222; 1e-30 | 168–181; 8e-74 |
| indefinite, 1 to 100 | 200 | 353–398; 1e-2 | 712–811; 1e-11 | 540–595; 4e-30 | 399–428; 3e-73 |
| singular, one in ten zero | 10 | 12–15; 4e-1 | 12–14; 4e-1 | 12–14; 4e-1 | 12–14; 4e-1 |
| singular, one in ten zero | 20 | 29–33; 7e-1 | 25–28; 7e-1 | 24–28; 7e-1 | 25–28; 7e-1 |
| singular, one in ten zero | 50 | 89–109; 1 | 80–95; 1 | 70–79; 1 | 66–76; 1 |
| singular, one in ten zero | 100 | 210–236; 1 | 240–269; 1 | 178–192; 1 | 147–157; 1 |
| singular, one in ten zero | 200 | 331–371; 1 | 614–706; 1 | 481–515; 1 | 356–373; 1 |
| nearly singular, one at $\sqrt e$ | 10 | 13–15; 4e-1 | 19–23; 8e-7 | 19–20; 5e-16 | 19–19; 1e-37 |
| nearly singular, one at $\sqrt e$ | 20 | 30–37; 4e-1 | 46–50; 3e-6 | 41–44; 1e-15 | 39–40; 3e-37 |
| nearly singular, one at $\sqrt e$ | 50 | 103–132; 1 | 156–181; 9e-6 | 125–137; 2e-14 | 110–117; 1e-36 |
| nearly singular, one at $\sqrt e$ | 100 | 236–264; 4e-1 | 401–426; 1e-5 | 333–361; 6e-15 | 262–272; 4e-37 |
| nearly singular, one at $\sqrt e$ | 200 | 353–395; 5e-1 | 949–1058; 6e-5 | 840–893; 2e-14 | 664–681; 1e-35 |

- All 500 runs are `solved`, in one cycle except in binary128 for some of the smallest indefinite systems, which need a second one. The largest residual is 0.9986 of its threshold.
- An indefinite system needs more steps than a definite one with the same magnitudes, and more than $n$: from $n=50$ to 200 up to 4.1 times $n$, for the nearly singular ones 5.3 times, most in binary64. The wider types need fewer, because the orthogonality lasts longer.
- For singular systems the error is that against $x$, whose part in the null space cannot be found; the residual is as small as for the others. With one eigenvalue of $10^{-4}$ or $\sqrt e$ the error is larger by its inverse, and in binary32 the solution has no correct digit although its residual is small.
- `negative_curvature` is set in all runs with negative eigenvalues and in no other. `near_singular` is set in none, also for the nominally singular matrices: $y=Ax$ has almost no component along the eigenvectors of the smallest eigenvalues. The missing flag is no proof of anything.

<a id="solver-out-of-reach"></a>
*Threshold out of reach.* The same systems with the threshold $\nu/8$ and twice as many steps as before: 48 of 500 end `solved`, 363 `no_progress` after two to five cycles and 89 `not_converged`. The largest residual left is $6.3\nu$, in binary32. The residuals are those of the last cycle, which need not be the smallest ones of the run. One nominally singular system, $n=10$, binary64, seed 10004, with different limits:

| Limit, all steps in one cycle, `not_converged` | 15 | 25 | 30 | 40 | 100 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Last recomputed residual over $\nu$ | 0.367 | 0.183 | 0.459 | 1.57e11 | 5.79e13 |
| The same over $\max\lvert y\rvert$ | 4.2e-16 | 2.1e-16 | 5.2e-16 | 1.8e-4 | 6.6e-2 |

The estimate does not reach the threshold, the cycle goes on, and rounding errors destroy the solution. The recomputed residual shows it and the outcome is `not_converged`, so that nothing wrong is accepted. None of these five residuals meets the threshold, so that the best of these vectors would be no solution either. The solver is not changed for this. A threshold must be within reach of the type, which the [calibration](mp2-gradients.md#calibration-b) of the response has to ensure.
