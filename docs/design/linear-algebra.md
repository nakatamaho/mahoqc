# Linear algebra

Status: Accepted by the owner on 2026-12-08 with milestones M0 and M1. The items in [Decisions](#decisions) are
settled. The interfaces described here are those the module implements; the
headers under
[`modules/linalg/include/mahoqc/linalg/`](../../modules/linalg/include/mahoqc/linalg/)
state each contract in full. Open items are listed under
[Open questions](#open-questions).

This document specifies the containers of the `linalg` module and how they meet
BLAS, LAPACK, and MPLAPACK. Scalar types are specified in
[`scalar-types.md`](scalar-types.md).

<a id="decisions"></a>
## Decisions

| Topic | Decision |
| --- | --- |
| Containers | MahoQC defines its own small set of container and view classes. |
| Storage order | Column-major, indices from zero. |
| Index type | `std::int64_t` for every size, index, and loop counter. |
| Initial value | An owning container is filled with zero when it is created. |
| Views | A matrix view holds a pointer, the number of rows, the number of columns, and the leading dimension. |
| Back ends | BLAS and LAPACK for binary32 and binary64, MPLAPACK for the other scalar types. |
| BLAS/LAPACK integers | ILP64 is required: the BLAS and LAPACK libraries use 64-bit integers. |
| Operation names | Descriptive names, such as `multiply` and `symmetric_eigen`. |
| Copying | An owning container is movable but not implicitly copyable. A copy is made only by calling `clone()`. |

<a id="index-type"></a>
## Index type

`mahoqc::Index` is an alias of `std::int64_t`. It is the type of every dimension,
index, and loop counter in MahoQC, including the dimensions of tensors, whose
element counts exceed the range of 32-bit integers for modest basis sets.

- A negative dimension or index is an error.
- Products of dimensions are computed in `Index` and checked for overflow where
  the factors come from input.
- BLAS and LAPACK are required in their ILP64 form, so an `Index` is passed to
  them without conversion. An ILP64 library can export the same symbol names as
  an LP64 one, so the width cannot be read from the symbols. At configure time
  the build links a probe,
  [`cmake/check_lapack_ilp64.cpp`](../../cmake/check_lapack_ilp64.cpp), through
  the same libraries as the module and runs it. The probe calls each routine
  `linalg` uses (`sgemm`, `dgemm`, `ssyev`, `dsyev`, `sgesvd`, `dgesvd`) with arguments that a
  library reading 32-bit integers rejects or answers differently: a leading
  dimension of $2^{32}-1$ for the products and a status argument preset to
  $-1$ for the eigensolvers. Configuration fails unless the probe exits with
  status 0 and prints exactly `ILP64`. The probe covers these six routines
  only; a routine added to `linalg` is added to the probe.
- The file names of the libraries found are recorded through
  `backend_description()`; see
  [Back-end threads and identity](#back-end-threads-and-identity).
- MPLAPACK is built with 64-bit integers, set explicitly, so its integer type is
  `std::int64_t` as well.
- Where another back end uses a different integer type, the conversion is made
  inside `linalg`, is checked, and fails with an error instead of truncating.

## Storage

Element `(row, column)` of a matrix is stored at offset
`row + column * leading_dimension` from the first element. The leading dimension
is the distance in elements between the starts of two consecutive columns. It
equals the number of rows for an owning matrix with at least one row and may be
larger for a view of part of a matrix.

Element `(i, j, k, l)` of a four-index tensor with dimensions `n1, n2, n3, n4` is
stored at offset `i + n1 * (j + n2 * (k + n3 * l))`: the first index varies
fastest.

## Types

| Type | Owns storage | Holds |
| --- | --- | --- |
| `Vector<Scalar>` | Yes | Size and contiguous elements |
| `Matrix<Scalar>` | Yes | Rows, columns, contiguous elements; leading dimension equals `max(1, rows)` |
| `Tensor4<Scalar>` | Yes | Four dimensions and contiguous elements |
| `VectorView<Scalar>`, `ConstVectorView<Scalar>` | No | Pointer, size, increment |
| `MatrixView<Scalar>`, `ConstMatrixView<Scalar>` | No | Pointer, rows, columns, leading dimension |
| `Vec3<Real>` | Yes | Three components, for coordinates |

Symmetric and Hermitian matrices use `Matrix` with full storage. Packed storage
is not part of the reference path.

### Owning containers

- Construction takes the dimensions and sets every element to zero. Elements are
  constructed and destroyed properly, so the containers work for scalar types
  that manage their own memory.
- Storage is one contiguous block. A dimension may be zero. The leading
  dimension of an owning matrix is `max(1, rows)`, the smallest value the back
  ends accept.
- For `mpfr`, the elements have the precision of the numerical context of
  [`runtime-model.md`](runtime-model.md#numerical-context). This holds also for
  `Vec3` built from three values and for `clone()`: each element is created at
  the precision of the process and then assigned, so a value of another
  precision is rounded to it.
- A number of elements beyond the range of `Index` throws an error of kind
  `internal_error`. A number within that range but beyond the largest array a
  `std::vector` of the element type can hold throws an error of kind
  `invalid_input`, before any allocation. A failed allocation of a size below
  that limit throws `std::bad_alloc`, which `linalg` does not translate (see
  [`runtime-model.md`](runtime-model.md#errors)). A `Tensor4` with a zero
  dimension is empty whatever its other dimensions are.
- An owning container can be moved. Its copy constructor and copy assignment are
  deleted; `clone()` returns a copy. An accidental copy of a large array is
  therefore a compile error.
- `data()` returns the pointer to the first element, in the form BLAS, LAPACK,
  and MPLAPACK expect.

### Views

- A view does not own its elements and must not outlive the container it refers
  to.
- A matrix view of a block of a matrix keeps the leading dimension of that
  matrix. A block can therefore be passed to a back-end routine without copying.
- A vector view has an increment, so that both a column (increment 1) and a row
  (increment equal to the leading dimension) of a matrix are vector views.
- A `Const` view gives read access only. Functions take `Const` views for inputs
  they do not modify.
- An owning container converts implicitly to a view of all of itself. The
  conversion is not available for a temporary container, so a view of an object
  that is about to be destroyed does not compile.
- The increment of a vector view is positive.

### Access

`matrix(row, column)` and `vector(index)` access an element. Indices are checked
when `NDEBUG` is not defined, or when the build enables sanitizers
(`MAHOQC_ENABLE_SANITIZERS=ON`, for which CMake defines `MAHOQC_SANITIZERS`),
and unchecked otherwise. A failed check throws an error of kind
`internal_error`. Blocks, rows, and columns are checked in every build.

## Container interface

An excerpt of the container interface; the headers are complete.

```cpp
namespace mahoqc {
using Index = std::int64_t;
}

namespace mahoqc::linalg {

template <typename Scalar>
class Matrix {
public:
    Matrix(Index rows, Index columns);            // all elements zero
    Matrix(Matrix&&) noexcept;                    // movable
    Matrix(const Matrix&) = delete;               // no implicit copy
    Matrix clone() const;                         // explicit copy

    Index rows() const noexcept;
    Index columns() const noexcept;
    Index leading_dimension() const noexcept;     // equals max(1, rows())

    Scalar& operator()(Index row, Index column);
    const Scalar& operator()(Index row, Index column) const;

    Scalar* data() noexcept;
    const Scalar* data() const noexcept;

    MatrixView<Scalar> block(Index first_row, Index first_column,
                             Index rows, Index columns);
    VectorView<Scalar> column(Index column);
    VectorView<Scalar> row(Index row);
};

template <typename Scalar>
class MatrixView {
public:
    MatrixView(Scalar* data, Index rows, Index columns, Index leading_dimension);

    Index rows() const noexcept;
    Index columns() const noexcept;
    Index leading_dimension() const noexcept;

    Scalar& operator()(Index row, Index column) const;
    Scalar* data() const noexcept;
};

}  // namespace mahoqc::linalg
```

Use in a module:

```cpp
linalg::Matrix<Real> overlap_matrix(basis_size, basis_size);
overlap_matrix(ao_row, ao_column) = value;

linalg::Vector<Real> eigenvalues(basis_size);
linalg::symmetric_eigen(overlap_matrix, eigenvalues);   // overwrites its input
```

## Back ends

Operations are free functions in `linalg` that take views. They have
descriptive names, following [`code-naming.md`](code-naming.md), and the
documentation of each function names the BLAS, LAPACK, or MPLAPACK routine it
calls. Each function selects
its back end from the scalar type at compile time: BLAS or LAPACK for binary32
and binary64, MPLAPACK otherwise. A function:

- validates its arguments before the back-end call, because the back ends
  terminate the process on an invalid argument
  ([`runtime-model.md`](runtime-model.md#errors));
- returns at once, without a back-end call, when a dimension is zero; where
  the result is still defined by the other arguments, as `beta * C` is for a
  matrix product with an empty inner dimension, `linalg` computes it itself;
- passes `data()`, the dimensions, and the leading dimension to the back end
  without copying;
- performs the workspace query and allocation itself;
- converts a nonzero status from the back end into an error;
- documents which of its arguments it overwrites; and
- requires that an output argument does not overlap any other argument, unless
  its documentation permits a stated overlap.

The headers of BLAS, LAPACK, and MPLAPACK are included only by source files of
`linalg`, never by a MahoQC header. The MPLAPACK headers declare names in the
global namespace and require a particular configuration of gmpfrxx_mkII; keeping
them out of headers confines both. The operations are therefore declared in the
`linalg` headers and defined in its source files for each enabled scalar type.

Quantum-chemistry modules call these functions only. They do not call BLAS,
LAPACK, or MPLAPACK directly, so the choice of back end stays in one module.

## Operations

Declared in
[`operations.hpp`](../../modules/linalg/include/mahoqc/linalg/operations.hpp)
for each enabled real type (`Real` below): binary32, binary64, and, when
built, binary128 and `mpfr`. Complex operations are not provided.

```cpp
enum class Transpose { none, transpose };

void multiply(Transpose transpose_left, Transpose transpose_right,
              const Real& alpha, ConstMatrixView<Real> left,
              ConstMatrixView<Real> right, const Real& beta,
              MatrixView<Real> result);

void symmetric_eigen(MatrixView<Real> matrix, VectorView<Real> eigenvalues);

template <RealScalar Real>
Index symmetric_eigen_workspace(Index order);
```

Rules common to `multiply` and `symmetric_eigen`, which take views:

- A violated precondition throws an error of kind `internal_error` before the
  back end is called.
- An output argument must not share memory with another view argument. The
  check compares the memory ranges from the first to the last element of each
  view, so views that interleave within one matrix are rejected as well.
- A negative status from the back end throws `internal_error`; a positive
  status throws `numerical_failure`.
- For `mpfr`, debug builds verify that the calling thread has established the
  numerical context and that every value passed in has the precision of the
  process. The verification is made before any dimension is examined for an
  early return, so it covers empty arguments and the case $k = 0$ of
  `multiply`.

`multiply` computes `result = alpha * op(left) * op(right) + beta * result`,
where `op(X)` is `X` or its transpose. `op(left)` is $m \times k$, `op(right)`
is $k \times n$, and `result` is $m \times n$. `result` must not share memory
with `left` or `right`. `alpha` and `beta` may refer to elements of `result`:
their values on entry are copied before `result` is written. When `beta` is
zero the elements of `result` on entry are not read. When $m$ or $n$ is zero
nothing is done; when $k$ is zero `result` becomes `beta * result`, computed in
`linalg`. Back end: `sgemm`, `dgemm`, or MPLAPACK `Rgemm`.

`symmetric_eigen` computes all eigenvalues and eigenvectors of a real symmetric
matrix from its lower triangle; the upper triangle is not referenced. On return
`eigenvalues`, which must have $n$ elements and increment 1, holds the
eigenvalues in ascending order, and column $j$ of `matrix` an eigenvector of
unit length, of unspecified sign, for eigenvalue $j$. The workspace is queried
and allocated in `linalg`. After a successful back-end call every eigenvalue is
checked to be finite; a NaN or an infinity throws `numerical_failure`, because
a matrix with an infinite element gives NaN eigenvalues with status zero. When
an error is thrown the contents of both arguments are not specified. Back end:
`ssyev`, `dsyev`, or MPLAPACK `Rsyev`.

<a id="symmetric-eigen-workspace"></a>
`symmetric_eigen_workspace<Real>(order)` serves [memory plans](rdm.md#memory-part-d). It takes no view, so
the rules above do not apply to it. It is instantiated for every enabled real type.

- **Result.** The number of scalars in the workspace that `symmetric_eigen` allocates for a matrix of this order. The one
  scalar that receives the answer of the query is not counted; a plan adds it. The result is zero for order zero, without a
  back-end call. Otherwise it is the larger of the documented minimum $\max(1,3n-1)$ and the optimum reported by the
  back end, which is accepted only as a finite, nonnegative size in the range that the scalar type can state.
- **Errors.** `internal_error` for a negative order, for an order whose square is not representable in `Index`, and for an
  invalid size or a negative status from the back end.
- **Range.** A square matrix view has checked its span before `symmetric_eigen` queries the back end; here there is no
  view, so $n\cdot n$ is checked first, before any allocation. A check of $3n$ is not enough: the back end forms its
  optimum from a larger multiple of $n$ in its own integers and can return a wrapped size with status zero.
- A caller that reports sizes beyond `Index` with another error kind checks them before the call.

For [M4 geometry](symmetry.md), `thin_svd<Real>` takes a finite constant
matrix view and returns owning left columns, descending nonnegative singular
values and transposed right columns. Both short dimensions equal the smaller
input dimension. Use `sgesvd`, `dgesvd` or `Rgesvd` with both jobs S on a
private copy; check status and finiteness. Verify rectangular cases by
reconstruction, orthogonality and known spectra, including deficient rank.

<a id="metric-orthonormality"></a>
## Orthonormality in a metric

Implemented on 2026-12-26 for the [metric step](../../ROADMAP.md#metric-step). One place for the product, the
correction and the limits that all modules use. The equations are in
the [SCF derivation](../derivations/scf/hartree-fock.md#rounding-errors-of-the-retained-frame), the symbols in the
[notation](../formulation/notation.md#metric-notation). The header is
[`mahoqc/linalg/metric.hpp`](../../modules/linalg/include/mahoqc/linalg/metric.hpp), for every enabled real type.

| Function | Contract |
| --- | --- |
| `multiply_accurate(A, B)` | $AB$ with the rounding errors of all products and sums carried in a second sum ([`SCF-EQ-104`](../derivations/scf/hartree-fock.md#scf-eq-104), [`SCF-EQ-110`](../derivations/scf/hartree-fock.md#scf-eq-110)). Not a correctly rounded product. The error of a product $p=\mathrm{fl}(ax)$ is $\mathrm{fl}(ax-p)$ with one rounding, from `math::fma`; that of a sum $c=\mathrm{fl}(b+p)$ is $\mathrm{fl}(\mathrm{fl}(b-\mathrm{fl}(c-d))+\mathrm{fl}(p-d))$ with $d=\mathrm{fl}(c-b)$, whichever of $b$ and $p$ is larger ([sources](../notes/scf/m3-scf-notes.md#metric-comparison), checked by `symbolic-metric`). Contraction stays switched off for all other code. It does not look for lost products: the [slices of MP2](mp2.md#metric-step) keep their own range test |
| `gram_defect(X, SX)` | Frobenius norm of $X^T(SX)-I$, scaled before squaring, from an ordinary product. Empty if an element or the norm is not finite |
| `orthonormalize(S, X, target)` | One step [`SCF-EQ-006`](../formulation/scf/hartree-fock.md#scf-eq-006), and a second only if the defect exceeds `target`. Each defect is measured with the accurate $SX$. The update is formed as a product and then subtracted once ([`SCF-EQ-106`](../derivations/scf/hartree-fock.md#scf-eq-106)). A step that does not reduce the defect is dropped, also at a tie. A defect that is not finite is `numerical_failure`. Returns the vectors, $SX$ and the defect |
| `metric_limit(eigenvalues, n)` | $\tau_X$ below, from **all** eigenvalues of $S$ in ascending order, equal ones allowed; $K$ is their number, the $n$ largest are the retained ones |
| `invariance_limit(eigenvalues, n)` | $e\operatorname{cond}_{\mathrm r}$ alone, for tests that take the larger of their own limit and this one |

**Order of the checks** in both limits: $1\le n\le K$, which also excludes an empty spectrum; every eigenvalue finite;
ascending order; the $n$ retained ones positive (a dropped one may be zero or negative, `reduce_overlap` has its own test for that); $Ke<1$, **before** $a_K$ is
evaluated, whose denominator would otherwise be zero or negative; the limit itself below 1/4, each function its own. If one fails, there is **no limit** and
the caller refuses. Bad data never give a wider limit. The refusal of $qe\ge1$ or $a_q\ge1/4$ stays in every test with its own $q$ and comes before the larger value is taken.

**Limits.** With $a_K=32Ke/(1-Ke)$, the [arithmetic gate](symmetry.md#arithmetic-gates) and only limit until this step,
the limit of the metric defect is
$\tau_X=\max(a_K,8e\operatorname{cond}_{\mathrm r}^{1/2})$ (owner decision, 2026-12-26).
It equals $a_K$ as long as $\operatorname{cond}_{\mathrm r}^{1/2}\le4K/(1-Ke)$. Where it is larger,
$\operatorname{cond}_{\mathrm r}>64$ (for $K\ge2$), and then $e\operatorname{cond}_{\mathrm r}$ is larger still.

These limits are **empirical rules for refusing, not bounds of the rounding error**:

- The derivation gives the scale $e\operatorname{cond}_{\mathrm r}^{1/2}$ for corrected vectors and
  $e\operatorname{cond}_{\mathrm r}$ for a missing invariance. The factors 8 and 1 come
  from measurements of a trial program on 17 molecules and one atom, which the
  [verification](../verification/scf.md#metric-results) repeats with this code.
- The proved bounds contain $\sum_us_{\max}/s_u$ and other dimension factors and can be larger than the limit. Correct
  vectors can therefore be refused. Example: 256 equal pairs of functions with overlap
  $1-2^{-25}$. For one exactly orthonormal frame, [rounding its entries once](../derivations/scf/hartree-fock.md#metric-verification)
  to binary64 gives 1.17 times the limit. This is a statement about that frame. A program may choose another basis of the equal eigenvalues, and corrects it.
- A larger factor is not the remedy: it would also accept vectors whose correction
  was lost. The refusal is visible, and a larger `overlap_eigenvalue`
  avoids it. A wider type need not help, since defect and limit scale alike, but it can: the ratio depends on the single roundings
  and is 0.24 for the same frame in 113 bits and 0.26 in 256 bits.
- A small defect does not prove that orbitals are right ([`SCF-EQ-107`](../derivations/scf/hartree-fock.md#scf-eq-107)).

The norms, products and limits are one
implementation; each module keeps its own order of checks and its messages.

**Cost.** One measurement is of order $K^2n+Kn^2$. At its peak a step holds two frames,
two images and two $n\times n$ matrices; the update is formed in the place of the new frame. No optimization before a measured need.

<a id="back-end-threads-and-identity"></a>
## Back-end threads and identity

Declared in
[`backend_control.hpp`](../../modules/linalg/include/mahoqc/linalg/backend_control.hpp).
The settings are global to the process and are made by the executable from its
main thread before any operation runs.

```cpp
void set_backend_threads(Index count);
Index backend_threads();
std::string backend_description();
```

- At configure time the build links small programs through the same libraries
  as the module to find whether the library provides
  `openblas_set_num_threads` and `openblas_get_num_threads`, and whether it
  provides `openblas_get_config`.
- `set_backend_threads(count)` requires `count >= 1`, otherwise it throws
  `invalid_input`. With the OpenBLAS functions it calls
  `openblas_set_num_threads`; the library may grant fewer threads, and
  `backend_threads()` returns `openblas_get_num_threads()`, the number in
  effect. The setting overrides the environment variable
  `OPENBLAS_NUM_THREADS`.
- Without them, a count of 1 is accepted only when the build declares the
  library serial with the CMake option `MAHOQC_BLAS_SERIAL`, and
  `backend_threads()` then returns 1. Any other request, and
  `backend_threads()` for a library not declared serial, throws `unsupported`
  with a message that names the missing control.
- The MPLAPACK back ends, for binary128 and `mpfr`, are serial; there is
  nothing to set.
- `backend_description()` returns `BLAS and LAPACK: ` followed by the file
  names of the libraries found at configure time, without their directories so
  that no path of the build machine reaches the output, and, when the library
  provides `openblas_get_config`, `; OpenBLAS configuration: ` and the string
  it returns. Linker options such as `-lm` in the list of libraries are left
  out.
- The test programs run with `OPENBLAS_NUM_THREADS=1`, and their
  hostile-environment variants with `OPENBLAS_NUM_THREADS=8` to show that
  `set_backend_threads(1)` takes precedence.

<a id="open-questions"></a>
## Open questions

- **Resource exhaustion.** No error kind exists for it. A failed allocation
  throws `std::bad_alloc`, which the executable reports as `internal_error`
  with the message "out of memory" ([`runtime-model.md`](runtime-model.md#errors)).
  Whether a kind such as `resource_exhausted` is added is open.
- **Thread control for other vendors.** Only the OpenBLAS functions are
  detected. A library with another control, such as FlexiBLAS or Intel MKL,
  can be used only by declaring it serial with `MAHOQC_BLAS_SERIAL`, which is
  correct only if it is in fact serial.
- **Complex operations.** `multiply` and `symmetric_eigen` exist for the real
  types only; complex operations are added with the milestone that needs them.

Deferred until they are needed, by decision:

- **Alignment.** Whether storage for binary32 and binary64 is over-aligned for
  vector instructions.
- **Tensors of other ranks.** Whether a three-index tensor, needed for density
  fitting, is a separate class or `Tensor4` is replaced by a general rank.
