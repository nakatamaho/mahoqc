# Side-car files

Status: Draft design for milestone M0. All questions raised in drafting are
decided. The document becomes normative when the `io` module implements it.

A side-car file holds the elements of one large array. The JSON output describes
the file; the file itself contains nothing but elements. This document completes
the description of array quantities in
[`input-output-schema.md`](input-output-schema.md).

## Description in the output

```json
{
  "unit": "hartree",
  "shape": [7, 7, 7, 7],
  "file": "water.eri.bin",
  "element_type": "binary64",
  "complex": false,
  "byte_order": "little",
  "symmetry": "none",
  "sha256": "..."
}
```

| Field | Meaning |
| --- | --- |
| `unit` | Unit of the elements |
| `shape` | Dimensions of the array, first index first |
| `file` | Name of the side-car file. It lies in the output directory, which the echoed input states as `output.directory` |
| `element_type` | A scalar type name from [`scalar-types.md`](scalar-types.md) |
| `precision_bits` | Present only for `mpfr`: the precision of the elements |
| `complex` | Whether each element is a pair of real and imaginary part |
| `byte_order` | Present only for binary files: always `little` |
| `symmetry` | `none`, or the name of a packing defined in this document |
| `sha256` | SHA-256 of the bytes of the file |

## Element order

Elements are stored with the first index varying fastest, which is the storage
order of [`linear-algebra.md`](linear-algebra.md). Element `(i, j, k, l)` of an
array with dimensions `n1, n2, n3, n4` is element number
`i + n1 * (j + n2 * (k + n3 * l))` of the file, counting from zero. A complex
element is stored as its real part followed by its imaginary part.

Only `symmetry` equal to `none` is defined at present: every element of the
array is stored. A packed layout is added to this document, with a name and an
index formula, when a module first needs it.

## Binary files

Scalar types `binary32`, `binary64`, and `binary128` are stored in binary files
with the extension `.bin`.

- The file is the sequence of elements and nothing else: no header, no padding,
  no trailer.
- Each real number is the IEEE 754 interchange encoding of its format, in 4, 8,
  or 16 bytes, least significant byte first. A machine with another byte order
  converts on writing and reading.
- The size of the file is the product of the dimensions times the element size,
  doubled for complex elements. A reader checks the size and the checksum before
  it uses the data.

A `binary32` or `binary64` file can be read by general tools from the
description alone. With NumPy, for example:

```python
import numpy as np
eri = np.fromfile("water.eri.bin", dtype="<f8").reshape((7, 7, 7, 7), order="F")
```

General tools often have no type for IEEE binary128. On x86-64, the NumPy type
named `float128` is the 80-bit extended format, not binary128, and must not be
used for these files; a `binary128` file needs a reader written for the
encoding.

## Text files for multiple precision

The scalar type `mpfr` is stored in a text file with the extension `.txt`.

- Each line holds one element: a decimal number in the form
  [`scalar-types.md`](scalar-types.md#output) fixes for `mpfr`, without
  quotation marks. A complex element is two such numbers separated by one
  space.
- Lines end with a line feed. There is no header and no blank line.

A text layout is chosen because it does not depend on the internal
representation of any multiple-precision library.

## Names and location

A side-car file is named `<prefix>.<quantity>.<extension>`, where the quantity
name is fixed by the module that writes it. The `output` section of the input
document gives the directory, the prefix, and the inline limit
([`input-output-schema.md`](input-output-schema.md#output-options)). The default
prefix is the name of the input file without its extension, and the default
directory is the input directory. If the input arrives on standard input and a
side-car file is required, the prefix must be given; otherwise the calculation
stops with an error.

The output document itself is written to standard output and has no location of
its own. The side-car files are found through the output directory it records.

A file is written under a temporary name and renamed when complete, so an
interrupted run does not leave a truncated file under the final name.

## Which arrays use a side-car file

Whether a quantity may leave the JSON document depends on what it is indexed by,
not only on its size.

| Quantity | Examples | Where it is written |
| --- | --- | --- |
| The system and per-atom quantities | Geometry, element list, gradient, atomic charges | Always inline, whatever the number of atoms |
| Scalars and iteration histories | Energies, convergence history | Always inline |
| Arrays indexed by basis functions or orbitals | Overlap, Fock, and density matrices, orbital coefficients, two-electron integrals | Inline up to the inline limit, in a side-car file above it |

The geometry is never moved to a side-car file: the output document alone must
identify the system and suffice to repeat the calculation. The inline limit is
an input option and counts the elements of one array. Its default is 1024
elements.
