# Input and output schema

Status: Draft design for milestone M0. The general structure is decided. The
sections for methods and basis sets are added when their modules are designed.

This document specifies the JSON documents that MahoQC executables read and
write. It is the authoritative format of MahoQC; other formats are reached
through converters ([`architecture.md`](architecture.md)). Number handling
follows [`scalar-types.md`](scalar-types.md), and units follow
[`units-and-constants.md`](units-and-constants.md).

## Decided

- Each executable reads one JSON document and writes one JSON document to
  standard output. Diagnostics go to standard error. The command line is
  specified in [`runtime-model.md`](runtime-model.md#executables).
- Large arrays are written to binary side-car files that the output describes.
- A geometry is given inline or as a reference to an XYZ file. Coordinates
  without a stated unit are in angstrom.
- Output quantities are in atomic units and state their unit.
- Every document carries a schema version, and every output carries a
  provenance record.

## JSON profile

- Documents are UTF-8 JSON as defined by RFC 8259 ([bibliography](../references/bibliography.md#rfc-8259)).
- Keys are lower-case words joined by underscores. A key occurs at most once in
  an object.
- NaN and infinity are never written, and are rejected on input.
- An unknown key in an input document is an error. A misspelled option is
  therefore reported instead of being ignored.
- The order of keys in an output document is fixed by this schema, and the form
  of every number is fixed by [`scalar-types.md`](scalar-types.md#output). Two
  runs with the same input therefore produce the same bytes outside the `run`
  record described below, under the conditions of
  [`runtime-model.md`](runtime-model.md#reproducibility).

## Schema identification

Every document begins with its schema record.

```json
{ "schema": { "name": "mahoqc-input", "version": 1 } }
```

`name` is `mahoqc-input` or `mahoqc-output`. `version` is an integer that
increases whenever a document valid under the old version would be read
differently, or rejected, under the new one. An executable accepts exactly one
version. A migration tool converts documents between consecutive versions, as
required by [`regression/README.md`](../../regression/README.md).

## Numbers

| Kind | Representation |
| --- | --- |
| Integer | JSON number without fraction or exponent, within the range of a signed 64-bit integer |
| Real, scalar type `binary32` or `binary64` | JSON number in scientific form, with the fewest digits that read back to the same value |
| Real, any other scalar type | JSON string holding a decimal number in scientific form with the fixed digit count of that type |
| Complex | Array of two reals: real part, imaginary part |

The exact form for each type is given in
[`scalar-types.md`](scalar-types.md#output). A real is always written with an
exponent, so it cannot be mistaken for an integer.

On input, a real value may be given as a JSON number or as a string. In both
cases its decimal text is the datum: the reader keeps the text of the number and
converts it once, to the working scalar type, with correct rounding. The reader
never passes an input number through `double`. The text inside a string follows
the number grammar of JSON. A value outside the range of the working type is an
error, as specified in [`scalar-types.md`](scalar-types.md#decimal-data).

The output states the scalar type that produced it, so a consumer knows which of
the two real representations to expect.

## Quantities

A physical quantity is an object with its unit.

```json
{ "value": -76.02676, "unit": "hartree" }
```

An array quantity gives its shape and its elements in a flat list, first index
varying fastest, which is the storage order of
[`linear-algebra.md`](linear-algebra.md).

```json
{ "unit": "bohr", "shape": [3, 2], "values": [0, 0, 0, 0, 0, 1.4] }
```

An array of complex elements has `"complex": true`, and each entry of `values`
is a two-element array of real and imaginary part.

A large array is replaced by a reference to a side-car file.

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

The side-car file holds the elements in the same order as `values` would. Its
layout is specified in [`side-car-format.md`](side-car-format.md).

The positions of the atoms in an input geometry are written per atom, as shown
under [Geometry](#geometry), and not in this array form.

Dimensionless values, counts, labels, and options are plain JSON values without
a unit.

## Input document

```json
{
  "schema": { "name": "mahoqc-input", "version": 1 },
  "system": {
    "geometry": { "file": "water.xyz" },
    "charge": 0,
    "multiplicity": 1
  },
  "method": { "name": "hf" },
  "numerics": { "scalar_type": "binary64" }
}
```

| Section | Content | Specified in |
| --- | --- | --- |
| `schema` | Schema name and version | This document |
| `system` | Geometry, total charge, spin multiplicity | This document and the `system` module design (M1) |
| `method` | Method name and its options | The design document of each method module |
| `basis` | Basis set selection, where the method uses one | The `basis` module design (M2) |
| `numerics` | Scalar type, precision for `mpfr`, thread count, thresholds | This document and [`scalar-types.md`](scalar-types.md) |
| `output` | Where side-car files are written and when | This document and [`side-car-format.md`](side-car-format.md) |

A section is added to the schema only when the module that reads it is designed.

<a id="geometry"></a>
### Geometry

The geometry is given in one of two forms.

```json
{ "file": "water.xyz" }
```

```json
{
  "unit": "angstrom",
  "atoms": [
    { "element": "O", "position": [0.0, 0.0, 0.1173] },
    { "element": "H", "position": [0.0, 0.7572, -0.4692] },
    { "element": "H", "position": [0.0, -0.7572, -0.4692] }
  ]
}
```

- `unit` is `angstrom` or `bohr`, and defaults to `angstrom`.
- A file path is relative to the input directory
  ([`runtime-model.md`](runtime-model.md#executables)).
- Atoms keep the order in which they are given. MahoQC does not reorder atoms and
  does not move or rotate the geometry.

An XYZ file is read as follows: the first line is the number of atoms, the
second line is a comment, and each following line is an element symbol and three
Cartesian coordinates in angstrom, separated by spaces or tabs. Anything else in
the file is an error. In detail:

- a line ends with a line feed, optionally preceded by a carriage return; the
  last line may lack its line end;
- lines that are empty or hold only white space are permitted after the last
  atom and nowhere else;
- an element symbol is written as in the periodic table, with an upper-case
  first letter and a lower-case second letter;
- a coordinate follows the number grammar of JSON, with an optional leading
  plus sign.

### Numerics

`scalar_type` is one of the names in [`scalar-types.md`](scalar-types.md).
`precision_bits` is given only for `mpfr` and defaults to 256. `threads` is the
number of threads the linear-algebra back ends use and defaults to 1. Thresholds
are optional; the defaults are functions of the precision, and the values in
effect are echoed in the output.

<a id="output-options"></a>
### Output options

```json
{ "output": { "directory": "results", "prefix": "water", "inline_limit": 1024 } }
```

- `directory` is where side-car files are written, relative to the input
  directory. It defaults to the input directory.
- `prefix` begins the name of every side-car file. It defaults to the name of
  the input file without its extension, and must be given when the input
  arrives on standard input and a side-car file is written.
- `inline_limit` is the largest number of elements of an array that is written
  inline. It defaults to 1024.

## Output document

```json
{
  "schema": { "name": "mahoqc-output", "version": 1 },
  "status": "success",
  "provenance": {
    "program": "mahoqc-hf",
    "version": "0.1.0",
    "source_revision": "…",
    "compiler": "…",
    "libraries": { "c_library": "…", "blas_lapack": "…" },
    "processor": "…",
    "scalar_type": { "name": "binary64", "precision_bits": 53, "rounding": "nearest_even" },
    "constants_set": "CODATA2022",
    "threads": { "linear_algebra": 1 }
  },
  "input": { },
  "thresholds": { },
  "results": { },
  "warnings": [],
  "run": { "started": "…", "wall_time_seconds": 1.2 }
}
```

| Section | Content |
| --- | --- |
| `status` | `success` or `error` |
| `provenance` | Everything that determines the numbers: program, source revision, compiler, the libraries in use with their versions (C library, BLAS and LAPACK, and, when enabled, GMP, MPFR, MPC, gmpfrxx_mkII, MPLAPACK), processor model, scalar type with its numerical context, constants set, thread counts |
| `input` | The complete input after defaults are filled in and referenced files are read, so the output alone suffices to repeat the calculation. Every number is echoed with the decimal text and the unit of the input, not after conversion; the contents of a referenced XYZ file are echoed as an inline geometry |
| `thresholds` | Every threshold in effect |
| `results` | The results, as quantities; defined by each method module |
| `warnings` | Conditions that did not stop the calculation |
| `run` | Values that differ between identical runs: start time and timings |

The `run` record is the only part of the output that may differ between two runs
of the same build with the same input. Comparison tools ignore it.

<a id="errors"></a>
### Errors

When a calculation fails, the executable still writes a valid output document,
with `status` set to `error` and an `error` record in place of `results`, and
exits with status 1. The kinds of error, and the fields that are `null` when the
failure precedes the reading of the input, are specified in
[`runtime-model.md`](runtime-model.md#errors).

```json
{ "error": { "kind": "invalid_input", "message": "…", "location": "system.charge" } }
```

## Converters

Converters for QCSchema and for the integral file format of
[Knowles and Handy (1989)](../references/bibliography.md#knowles-1989) are
separate tools that read and write the documents defined here. When the QCSchema
converter is written, the mapping between the two schemas is recorded in its own
design document, together with the version of the QCSchema definition that was
consulted.

## Choices made in drafting

The following alternatives were considered and decided.

| Topic | Decision | Alternative not taken |
| --- | --- | --- |
| Quantity representation | An object with `value` and `unit` | The unit in the key name |
| Reals wider than binary64 | Strings for those types only | Strings for every real |
| Unknown input keys | Error | Warning |
| `run` record | Start time and timings | Timings only |
| XYZ dialects | Plain XYZ only | Extended XYZ |
