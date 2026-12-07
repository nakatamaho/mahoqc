# Input and output schema

Status: Draft design for milestone M0. The decided points are listed first. The
structure below is a proposal, and the questions in
[Open questions](#open-questions) are undecided.

This document specifies the JSON documents that MahoQC executables read and
write. It is the authoritative format of MahoQC; other formats are reached
through converters ([`architecture.md`](architecture.md)). Number handling
follows [`scalar-types.md`](scalar-types.md), and units follow
[`units-and-constants.md`](units-and-constants.md).

## Decided

- Each executable reads one JSON document and writes one JSON document to
  standard output. Diagnostics go to standard error.
- Large arrays are written to binary side-car files that the output describes.
- A geometry is given inline or as a reference to an XYZ file. Coordinates
  without a stated unit are in angstrom.
- Output quantities are in atomic units and state their unit.
- Every document carries a schema version, and every output carries a
  provenance record.

## JSON profile

- Documents are UTF-8 JSON as defined by RFC 8259.
- Keys are lower-case words joined by underscores. A key occurs at most once in
  an object.
- NaN and infinity are never written, and are rejected on input.
- An unknown key in an input document is an error. A misspelled option is
  therefore reported instead of being ignored.
- The order of keys in an output document is fixed by this schema, so two runs
  of the same build with the same input produce the same bytes outside the
  `run` record described below.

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
| Real, scalar type `binary32` or `binary64` | JSON number, in the shortest decimal form that reads back to the same value |
| Real, any other scalar type | JSON string holding a decimal number with enough digits to read back to the same value |
| Complex | Array of two reals: real part, imaginary part |

On input, a real value may be given as a JSON number or as a string. In both
cases its decimal text is the datum: the reader keeps the text of the number and
converts it once, to the working scalar type, with correct rounding. The reader
never passes an input number through `double`.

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

A large array is replaced by a reference to a side-car file.

```json
{
  "unit": "hartree",
  "shape": [7, 7, 7, 7],
  "file": "water.eri.bin",
  "element_type": "binary64",
  "byte_order": "little",
  "symmetry": "none",
  "sha256": "..."
}
```

The side-car file holds the elements in the same order as `values` would. Its
exact layout, and the layout for scalar types wider than binary64, are specified
in the side-car format document of milestone M0.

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
| `numerics` | Scalar type, precision for `mpfr`, thresholds | This document and [`scalar-types.md`](scalar-types.md) |

A section is added to the schema only when the module that reads it is designed.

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
- A file path is relative to the directory of the input document.
- Atoms keep the order in which they are given. MahoQC does not reorder atoms and
  does not move or rotate the geometry.

An XYZ file is read as follows: the first line is the number of atoms, the
second line is a comment, and each following line is an element symbol and three
Cartesian coordinates in angstrom, separated by white space. Anything else in the
file is an error.

### Numerics

`scalar_type` is one of the names in [`scalar-types.md`](scalar-types.md).
`precision_bits` is given only for `mpfr` and defaults to 256. Thresholds are
optional; the defaults are functions of the precision, and the values in effect
are echoed in the output.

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
    "linear_algebra": "…",
    "scalar_type": { "name": "binary64", "precision_bits": 53 },
    "constants_set": "CODATA2022",
    "threads": 1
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
| `provenance` | Everything that determines the numbers: program, source revision, compiler, linear-algebra libraries, scalar type, constants set, thread count |
| `input` | The complete input after defaults are filled in and referenced files are read, so the output alone suffices to repeat the calculation |
| `thresholds` | Every threshold in effect |
| `results` | The results, as quantities; defined by each method module |
| `warnings` | Conditions that did not stop the calculation |
| `run` | Values that differ between identical runs: start time and timings |

The `run` record is the only part of the output that may differ between two runs
of the same build with the same input. Comparison tools ignore it.

### Errors

When a calculation fails, the executable still writes a valid output document,
with `status` set to `error` and an `error` record in place of `results`, and
exits with a nonzero status.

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

<a id="open-questions"></a>
## Open questions

1. **Quantity representation.** An object with `value` and `unit`, as proposed,
   or the unit in the key name, such as `energy_hartree`. The object form is
   uniform and self-describing; the key form is more compact.
2. **Real numbers outside binary64.** Strings for wider scalar types and JSON
   numbers for binary32 and binary64, as proposed, or strings always. The mixed
   rule keeps ordinary output convenient for common tools; strings always is
   uniform.
3. **Unknown keys.** An error, as proposed, or a warning.
4. **Time stamps.** Whether the `run` record contains the start time at all, or
   only timings.
5. **Extended XYZ.** Whether anything beyond the plain XYZ layout is accepted.
