# Linear algebra

Status: Draft design for milestone M0. The items in [Decisions](#decisions) are
settled. The interface sketches are illustrations; the exact interfaces are
fixed when the module is implemented.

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

## Index type

`mahoqc::Index` is an alias of `std::int64_t`. It is the type of every dimension,
index, and loop counter in MahoQC, including the dimensions of tensors, whose
element counts exceed the range of 32-bit integers for modest basis sets.

- A negative dimension or index is an error.
- Products of dimensions are computed in `Index` and checked for overflow where
  the factors come from input.
- BLAS and LAPACK are required in their ILP64 form, so an `Index` is passed to
  them without conversion. An ILP64 library can export the same symbol names as
  an LP64 one, so the width cannot be read from the symbols. The build runs a
  small test program against the library it found and rejects a library that
  reads 32-bit integers. The name and version the library reports, where it has
  an interface for that, are recorded in the output.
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
  [`runtime-model.md`](runtime-model.md#numerical-context).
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
in debug and sanitizer builds and unchecked in release builds.

## Interface sketch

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
- returns at once, without a back-end call, when a dimension is zero;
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

<a id="open-questions"></a>
## Open questions

None at present.

Deferred until they are needed, by decision:

- **Alignment.** Whether storage for binary32 and binary64 is over-aligned for
  vector instructions.
- **Tensors of other ranks.** Whether a three-index tensor, needed for density
  fitting, is a separate class or `Tensor4` is replaced by a general rank.
