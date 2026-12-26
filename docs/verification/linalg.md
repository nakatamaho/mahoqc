# Verification of `linalg`

Status: M0. This record covers the operations `multiply` and `symmetric_eigen`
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
