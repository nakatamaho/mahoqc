# The input document

Verified at M5 part E (2026-12-16, `de5cb5b`): M5 examples, restart and
output settings. Earlier checks at M5 part A (commit `bb48440`, 2026-12-14): the commands, examples
and quoted messages of this page were run with a Release build of that commit
(all four scalar types); conditions that this build cannot produce (a scalar
type not built, a serial BLAS, exhausted memory) are stated from the design
documents. Updated at M5 part B (working tree of part B on commit `4e5bdf0`,
2026-12-14): the row of `mahoqc-scf-gradient` in the section table, checked
with the executables of that tree. Updated at M5 part C (working tree of part
C on commit `0b78ec5`, 2026-12-14): the section `optimization` and the row of
`mahoqc-optimize`, checked with the executables of that tree.

Every MahoQC executable reads one JSON document, the `mahoqc-input` document,
version 2. This page describes the parts that all executables share:
`schema`, `system`, `numerics` and `output`, the geometry forms, the number
rules and the common errors. The sections `method`, `basis` and `symmetry`
are described on the page of each executable that reads them. The normative
definition is [`docs/design/input-output-schema.md`](../design/input-output-schema.md#input-document),
with numbers from [`docs/design/scalar-types.md`](../design/scalar-types.md#decimal-data)
and units from [`docs/design/units-and-constants.md`](../design/units-and-constants.md).

<a id="invocation"></a>
## Invocation

```text
mahoqc-<module> <input.json>
mahoqc-<module> -
```

`-` reads the input from standard input. The output document goes to standard
output, diagnostics to standard error, and the exit status is 0 when the
output `status` is `success` and 1 otherwise. A wrong number of arguments is
also reported by an error document (kind `invalid_input`, no location, a usage
message) with exit status 1, so standard output always carries one JSON
document ([`runtime-model.md`](../design/runtime-model.md#executables)).

The *input directory* is the directory of the input file, or the current
directory for standard input. Relative paths in the input (`system.geometry.file`,
`output.directory`, `method.guess.file` of `mahoqc-scf`) are resolved against
it.

<a id="json-rules"></a>
## JSON rules

- UTF-8 JSON (RFC 8259). Keys are lower-case ASCII letters, digits and single
  underscores, beginning with a letter. A key occurs at most once in an object.
- `schema` must be the **first** member of the document.
- An **unknown key is an error**, at every level. A misspelled option is
  therefore reported, never ignored.
- Nesting deeper than 64 levels, NaN and infinity are errors.
- A real number may be given as a JSON number or as a string holding a JSON
  number (`1.4` or `"1.4"`). Its decimal text is converted once, with correct
  rounding, to the working scalar type; it never passes through `double`. A
  value outside the range of the type, or a nonzero value that rounds to zero,
  is an error. Use strings to give more digits than a JSON tool may keep.
- An integer is a JSON number without fraction or exponent, in the range of a
  signed 64-bit integer.

<a id="top-level-sections"></a>
## Top-level sections

| Key | Type | Required | Content |
| --- | --- | --- | --- |
| `schema` | object | yes | `{"name": "mahoqc-input", "version": 2}`; exactly these two members |
| `system` | object | yes | Geometry, charge, multiplicity ([below](#system)) |
| `method` | object | per executable | Method and its options; see each executable |
| `basis` | object | per executable | Basis set; see [`mahoqc-integrals`](mahoqc-integrals.md#the-basis-section) |
| `symmetry` | object | no | Point-group options; see [Symmetry](symmetry.md) |
| `frequencies` | object | no | Per-atom mass overrides; accepted only by [`mahoqc-frequencies`](mahoqc-frequencies.md#input), as is `numerics.thresholds.finite_difference_step` |
| `optimization` | object | no | Optimizer settings, accepted only by [`mahoqc-optimize`](mahoqc-optimize.md#input); every other executable refuses it as an unknown key |
| `numerics` | object | yes | Scalar type and numerical settings ([below](#numerics)) |
| `output` | object | no | Side-car location and inline limit ([below](#output)) |

Which of `method`, `basis` and `symmetry` an executable reads, passes through
or refuses:

| Executable | `method` | `basis` | `symmetry` |
| --- | --- | --- | --- |
| [`mahoqc-system`](mahoqc-system.md) | passed through (echoed, must be an object) | passed through | passed through |
| [`mahoqc-integrals`](mahoqc-integrals.md) | passed through | **required** | passed through |
| [`mahoqc-scf`](mahoqc-scf.md) | **required** | **required** | read (enabled by default) |
| [`mahoqc-symmetry`](mahoqc-symmetry.md) | **refused** (unknown key) | optional | read (`point_group`, `subgroup` only) |
| [`mahoqc-scf-gradient`](mahoqc-scf-gradient.md) | **required** | **required** | read (enabled by default), as for `mahoqc-scf` |
| [`mahoqc-frequencies`](mahoqc-frequencies.md) | **required** | **required** | read for the reference only (enabled by default) |
| [`mahoqc-optimize`](mahoqc-optimize.md) | **required** | **required** | read (enabled by default), as for `mahoqc-scf`; the working group is kept for the whole optimization |

"Passed through" means that the section must be an object, is not
interpreted, and is echoed in the output as given. You can therefore run the
input of an SCF calculation through `mahoqc-system` to obtain the nuclear
repulsion energy and the electron counts.

<a id="system"></a>
## `system`

| Key | Type | Default | Allowed values |
| --- | --- | --- | --- |
| `system.geometry` | object | required | One of the two forms below |
| `system.charge` | integer | required | Any integer that leaves a nonnegative electron count |
| `system.multiplicity` | integer | required | At least 1; $\mathcal M - 1 \le N$ and $\mathcal M - 1$ of the same parity as the electron count $N$ |

The electron counts follow from the nuclear charges, the charge and the
multiplicity by [`GEO-EQ-005`](../formulation/system/molecular-system.md#geo-eq-005),
[`GEO-EQ-009`](../formulation/system/molecular-system.md#geo-eq-009) and
[`GEO-EQ-010`](../formulation/system/molecular-system.md#geo-eq-010) (high-spin
convention, $N_{\alpha} \ge N_{\beta}$). Nuclei are point charges equal to the
atomic number of their element ([`GEO-EQ-001`](../formulation/system/molecular-system.md#geo-eq-001));
geometry has no isotope, mass or ghost-atom fields. Mass overrides belong in `frequencies.masses`.

<a id="geometry"></a>
### Geometry

Inline form:

| Key | Type | Default | Allowed values |
| --- | --- | --- | --- |
| `system.geometry.unit` | string | `angstrom` | `angstrom`, `bohr` |
| `system.geometry.atoms` | array of objects | required | At least one atom |
| `system.geometry.atoms[i].element` | string | required | An element symbol of atomic number 1 to 118, written as in the periodic table (`H`, `He`, `Og`) |
| `system.geometry.atoms[i].position` | array of three reals | required | Cartesian coordinates in `unit` |

File form:

| Key | Type | Default | Allowed values |
| --- | --- | --- | --- |
| `system.geometry.file` | string | required | Path of an XYZ file, relative to the input directory |

An XYZ file has the number of atoms on the first line (a decimal integer of at
least 1, without sign or leading zeros), a comment on the second line, and one
atom per following line: an element symbol and three coordinates **in
angstrom**, separated by spaces or tabs. Lines may end with LF or CRLF; blank
lines are allowed only after the last atom. Anything else is an error, located
at `system.geometry.file` with the file, line and column in the message. The
contents of the file are echoed in the output as an inline geometry.

MahoQC keeps the atoms in the given order and never moves or rotates the
geometry (a symmetry-enabled `mahoqc-scf` or `mahoqc-symmetry` run works on a
projected copy and reports it separately; the echo is unchanged). Positions are
converted to bohr with the CODATA 2022 Bohr radius
([`units-and-constants.md`](../design/units-and-constants.md#adjusted-constants)).
Two nuclei whose positions are equal in the working scalar type are an error.

<a id="numerics"></a>
## `numerics`

| Key | Type | Default | Allowed values |
| --- | --- | --- | --- |
| `numerics.scalar_type` | string | required | `binary32`, `binary64`, `binary128`, `mpfr`, as built ([Precision](precision.md)) |
| `numerics.precision_bits` | integer | 256 | Only for `mpfr`: 256 to 65536 inclusive. Given for another type it is an error |
| `numerics.threads` | integer | 1 | At least 1: the thread count of the BLAS and LAPACK library (`binary32`, `binary64`). MahoQC code itself is serial, and the MPLAPACK back ends of `binary128` and `mpfr` are serial |
| `numerics.thresholds` | object | `{}` | Only the names the executable declares, each a positive finite real; see each executable |

The output echoes the thresholds in effect in the top-level `thresholds`
record. An executable that declares no input threshold accepts only `{}`.

The cap limits memory use and computation time. Even within this range,
higher precision makes each number more expensive to store and process.

<a id="output"></a>
## `output`

| Key | Type | Default | Allowed values |
| --- | --- | --- | --- |
| `output.directory` | string | `.` | Nonempty relative path without a `..` component, resolved against the input directory. It must exist and be writable even for inline results; MahoQC does not create it |
| `output.prefix` | string | the input file name without its extension | A plain file name: ASCII letters, digits, `_`, `-`, `.`, not beginning with `.`. Required when the input comes from standard input and a side-car file is written |
| `output.inline_limit` | integer | 1024 | At least 0: largest inline size for arrays that allow either storage form. Some quantities, including M5 gradients, have [fixed storage](outputs.md#side-car-files) |

Side-car files are named `<prefix>.<quantity>.bin` (or `.txt` for `mpfr`) in
`output.directory`; see [Outputs](outputs.md#side-car-files). An existing file
of the same name is replaced.

<a id="errors-common-to-all-executables"></a>
## Errors common to all executables

Errors are reported in the error document described under
[Outputs](outputs.md#error-documents), always with exit status 1. Examples
observed with `mahoqc-system` (the same reader serves every executable):

| Condition | Kind | Location | Message |
| --- | --- | --- | --- |
| Malformed JSON | `invalid_input` | `line L, column C` | `JSON: <detail>` |
| `schema` not first | `invalid_input` | `schema` | `The schema record must be the first member of the document` |
| Other schema version | `invalid_input` | `schema.version` | `Schema version 1 is not supported; this program reads version 2` |
| Unknown key | `invalid_input` | the key, for example `numerics.thresholds.x` | `Unknown key "x"` |
| Section of the wrong JSON type | `invalid_input` | the section | `Expected an object, found a number` |
| Unknown scalar type | `invalid_input` | `numerics.scalar_type` | `Unknown scalar type "<name>"; the scalar types are binary32, binary64, binary128, and mpfr` |
| Scalar type not built | `unsupported` | `numerics.scalar_type` | `The scalar type <name> was not built into this program` |
| `precision_bits` for a type other than `mpfr` | `invalid_input` | `numerics.precision_bits` | `precision_bits is given only for the scalar type mpfr` |
| `precision_bits` above 65536 | `invalid_input` | `numerics.precision_bits` | `The precision of mpfr must be at most 65536 bits, not <n>` |
| `precision_bits` below 256 | `invalid_input` | `numerics.precision_bits` | `The precision of mpfr must be at least 256 bits, not <n>` |
| `threads` below 1 | `invalid_input` | `numerics.threads` | `The number of threads must be at least 1` |
| `threads` refused by the BLAS (a serial BLAS and `threads` above 1) | `invalid_input` | `numerics.threads` | the message of the linear-algebra layer |
| Missing or unwritable output directory | `io_failure` | `output.directory` | `Cannot write to output directory <dir>` or `Cannot create <dir>/<file>.partial-<hex>: ...` |
| Output directory with `..` or absolute | `invalid_input` | `output.directory` | `The output directory "<dir>" must be a nonempty relative path without a ".." component` |
| No prefix for standard input when a side-car is written | `invalid_input` | `output.prefix` | `A side-car file is written, so output.prefix must be given when the input arrives on standard input` |
| Unknown element | `invalid_input` | `system.geometry.atoms[i].element` | `"<symbol>" is not an element symbol; the elements with atomic numbers 1 to 118 are accepted` |
| Coordinate outside the range of the type | `invalid_input` | `system.geometry.atoms[i].position[k]` | `The number <text> is outside the range of <type>` |
| Charge too large | `invalid_input` | `system.charge` | `The charge <Q> exceeds the sum of the nuclear charges, <sum>; the electron count would be <N>` |
| Multiplicity below 1 | `invalid_input` | `system.multiplicity` | `The multiplicity must be at least 1` |
| Parity of multiplicity and electron count | `invalid_input` | `system.multiplicity` | `Multiplicity <M> is not possible with <N> electrons: the electron count and multiplicity - 1 must be both even or both odd` |
| Coincident nuclei | `invalid_input` | `system.geometry.atoms[j]` | `atoms[j] is at the same position as atoms[i] in <type>; two nuclei cannot coincide` |
| Input file unreadable | `io_failure` | `null` | `Not a readable regular file: <path>` |

The complete list of `system` errors, including the range checks of the
nuclear repulsion energy and the binary32 size limit, is in
[`system.md`](../design/system.md#validation-and-errors).
