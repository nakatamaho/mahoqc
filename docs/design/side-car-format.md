# Side-car files

Status: Accepted by the owner on 2026-12-08 with milestones M0 and M1. The `io`
module implements it, and it is normative.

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
| `file` | Name of the side-car file, a plain file name (see [Names and location](#names-and-location)). It lies in the output directory, which the echoed input states as `output.directory`, relative to the input directory |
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

With `symmetry` equal to `none` every element of the array is stored. A packed
layout is added to this document, with a name and an index formula, when a
module first needs it. The only one is `rdm_spin_blocks` (M8, accepted by the owner
on 2026-12-23; written since M8 part E).

<a id="rdm-spin-blocks"></a>
### Layout `rdm_spin_blocks`

It holds the Hermitian reduced density matrix of order `k` of one state over `n`
orbitals. The
description has one more member,
`"packing": {"order": k, "orbitals": n}`, present only for this layout, and
`shape` is `[L]` with

    T(m) = binomial(n, m) * binomial(n, k - m)
    L    = sum over m = 0..k of T(m) * (T(m) + 1) / 2

Blocks follow each other for `m = 0, 1, ..., k`, the number of alpha indices.
Orbitals are numbered from zero, `binomial(n, j)` is zero for `j > n`, and the
empty tuple has position zero. The tuple with increasing alpha orbitals
`a1 < ... < am` and increasing beta orbitals `b1 < ... < b(k-m)` has the position

    pos(t1 < ... < tj) = binomial(t1, 1) + ... + binomial(tj, j)
    i = pos(a) + binomial(n, m) * pos(b)

and the element with creation tuple `i` and annihilation tuple `j`, `i <= j`, is
number `i + j * (j + 1) / 2` **of its block**. Its position in the file is this
number plus the lengths `T(m') * (T(m') + 1) / 2` of all blocks `m' < m`. An element with `i > j` is the complex
conjugate of the stored `(j, i)`. Other index orders follow by antisymmetry with
the alpha indices before the beta ones. The definition of the element is
[`NOT-EQ-011`](../formulation/notation.md#not-eq-011), the index formula
[`RDM-EQ-024`](../formulation/rdm/rdm.md#rdm-eq-024). Elements that vanish by orbital
symmetry or electron count are stored as zeros. With no tuple at all `shape` is
`[0]` and the file is empty. A reader checks `L` against `packing`.

`mahoqc-mp2-gradient` (M10, part D) and `mahoqc-cc-gradient` (M11, part E) write the same layout, with the same index formula, for the
[energy-derivative matrices](mp2-gradients.md#mp2-gradient-files) of the second-order energy and of [CCSD and CCSD(T)](cc-gradients.md#program). They are real symmetric but not the
matrices of a state. A block with more indices of a spin than electrons of that spin can then be nonzero, so that a reader must not
skip it, and for UHF orbital `p` stands for another function in each spin. The description of the file does
not name the orbitals; `results.mp2_gradient.density.frame` or `results.cc_gradient.density.frame` does.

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
- Lines end with a line feed. There is no header and no blank line. The number
  of lines equals the number of elements.

A text layout is chosen because it does not depend on the internal
representation of any multiple-precision library.

<a id="names-and-location"></a>
## Names and location

A side-car file is named `<prefix>.<quantity>.<extension>`, where the quantity
name is fixed by the module that writes it and follows the key grammar of
[`input-output-schema.md`](input-output-schema.md#json-profile). The `output`
section of the input document gives the directory, the prefix, and the inline
limit ([`input-output-schema.md`](input-output-schema.md#output-options)). The
default prefix is the name of the input file without its extension, and the
default directory is the input directory. If the input arrives on standard input
and a side-car file is required, the prefix must be given; otherwise the
calculation stops with an error.

A **plain file name** is nonempty, consists only of the ASCII letters, the
digits, `_`, `-`, and `.`, and does not begin with `.`. It therefore has no
directory part, cannot name `.` or `..`, is valid UTF-8, and is portable. One
rule serves three places: a given `output.prefix`, the default prefix taken
from the input file name, and the `file` member of a description when a side-car
file is read. A prefix that breaks the rule is an input error at
`output.prefix`; a `file` that breaks it is an input error at the `file` member
of the description.

`output.directory` is a nonempty relative path without a `..` component,
resolved against the input directory. The output document itself is written to
standard output and has no location of its own. It echoes `output.directory` as
given, and each `file` is a name in that directory, so a side-car file is found
at `<input directory>/<output.directory>/<file>`, relative to the directory of
the input file. A missing output directory is not created; writing into it
fails with `io_failure`.

A file is written under a temporary name in the output directory and renamed to
its final name when complete, so an interrupted run does not leave a truncated
file under the final name. The temporary name is
`<final name>.partial-<16 random lower-case hexadecimal digits>`. It is created
as a new file that must not exist: an existing file or symbolic link of that
name is never opened, followed, or truncated, and another random suffix is
drawn instead. Two runs that write the same final name therefore never share a
temporary file. On any failure the temporary file is removed. An existing file
under the final name, from an earlier run, is replaced. This guarantee is
per file, not per output document. A later failure does not roll back any
completed rename; the resulting set may mix files from different runs. A module may
delay the renames until its checks have passed, as for the
[M8 density files](rdm.md#publication) and those of `mahoqc-mp2-gradient`, `mahoqc-cc-gradient`, `mahoqc-gausslet-scf` and `mahoqc-gausslet-mp2`; once they start, the same rule applies. Clarified in implementation (M8 part E):
such a file is closed and its checksum is known before the delay, and its name counts as used until the
file is published or discarded.

Within one process run a side-car file is written at most once: a quantity is
written at most once per output directory and prefix. A second write of the same
file would make the description of the first wrong, so it is refused as an
`internal_error`, a defect of the module that writes it. A write that failed
does not count.

<a id="reading"></a>
## Reading

A reader accepts a side-car file only of its own element type and, for `mpfr`,
of the precision of its process; a file is never converted to another type or
precision on reading. Before the contents are used, the size of a binary file
must equal the size the shape implies, the number of lines of a text file must
equal the element count of the shape, and the SHA-256 of the file must equal
`sha256`. The shape of a description is not trusted before these checks: no
storage is reserved for elements a file does not hold. Each element is decoded
exactly from its binary encoding or converted once from its decimal text. A
value that is not finite is an error.

## Which arrays use a side-car file

Whether a quantity may leave the JSON document depends on what it is indexed by,
not only on its size.

| Quantity | Examples | Where it is written |
| --- | --- | --- |
| The system and per-atom quantities | Geometry, element list, gradient, atomic charges | Always inline, whatever the number of atoms |
| Scalars and iteration histories | Energies, convergence history | Always inline |
| Arrays indexed by basis functions or orbitals | Overlap, Fock, and density matrices, orbital coefficients, two-electron integrals | Inline up to the inline limit, in a side-car file above it |

In [M3 SCF](scf.md), always write MO coefficients and density matrices as
side-cars, and keep orbital energies inline, independent of the inline limit.
The [restart archive](scf.md#replay-from-the-new-output) stores the verified
starting coefficient bytes unchanged under the normal side-car naming rules.

In [M8](rdm.md#side-cars), always write density matrices of CI roots as
side-cars, independent of the inline limit, and keep natural occupations inline.
The same holds for the [density files](mp2-gradients.md#mp2-gradient-files) of `mahoqc-mp2-gradient`, those of [`mahoqc-cc-gradient`](cc-gradients.md#program) and for the
[arrays](gausslet-executable.md#format) of `mahoqc-gausslet-scf`. Its error records are in the preparation type of the integrals, binary64 for binary32;
their description states it. The files of `mahoqc-gausslet-mp2` for the [active space](gausslet-mp2.md#implementation-c) are always side-cars too; its packed
two-electron integrals are an array of one dimension, whose order the document states.

The geometry is never moved to a side-car file: the output JSON identifies
the system on its own. Replay also requires the recorded numerical context,
applicable verified basis data and, for an SCF restart, the archived starting
coefficient side-cars. The inline limit is an input option and counts the
elements of one array. Its default is 1024 elements.
