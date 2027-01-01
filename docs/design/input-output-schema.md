# Input and output schema

Status: Accepted by the owner on 2026-12-08 with milestones M0 and M1. The
general structure is decided. The sections for methods and basis sets are added when their modules are designed.

This document specifies the JSON documents that MahoQC executables read and
write. It is the authoritative format of MahoQC; other formats are reached
through converters ([`architecture.md`](architecture.md)). Number handling
follows [`scalar-types.md`](scalar-types.md), and units follow
[`units-and-constants.md`](units-and-constants.md).

## Decided

- Each executable reads one JSON document and writes one JSON document to
  standard output. Diagnostics go to standard error. The command line is
  specified in [`runtime-model.md`](runtime-model.md#executables).
  `--version` given alone is the [only output that is not JSON](runtime-model.md#version-option)
  (owner decision, 2026-12-24).
- Large arrays are written to binary side-car files that the output describes.
- A geometry is given inline or as a reference to an XYZ file. Coordinates
  without a stated unit are in angstrom.
- Output quantities are in atomic units and state their unit.
- Every calculation input and every output carries a schema version, and every output carries a
  provenance record.

<a id="json-profile"></a>
## JSON profile

- Documents are UTF-8 JSON as defined by RFC 8259 ([bibliography](../references/bibliography.md#rfc-8259)).
- Keys are lower-case words joined by underscores: a key consists of the
  lower-case ASCII letters, the digits, and the underscore, begins with a
  letter, does not end with an underscore, and has no two underscores in a row
  (for example `sha256`, `inline_limit`). A key outside this grammar is an error
  on input. A key occurs at most once in an object. The basis-set data files
  of the Basis Set Exchange, which `basis` reads directly, are not MahoQC
  documents and are read under this profile without the key grammar
  ([`basis.md`](basis.md#source-and-format); clarified in implementation, M2
  part A). So is the index of the basis-set data directory, whose keys are
  basis-set names; the provenance records of the data are MahoQC documents
  and follow the whole profile ([`basis.md`](basis.md#reading-a-basis-set);
  M2 part C).
- Arrays and objects nest at most 64 levels deep; the outermost array or object
  is level 1. A deeper document is an error on input.
- NaN and infinity are never written, and are rejected on input.
- An unknown key in an input document is an error. A misspelled option is
  therefore reported instead of being ignored.
- The order of keys in an output document is fixed by this schema, and the form
  of every number is fixed by [`scalar-types.md`](scalar-types.md#output). Two
  runs with the same input and the same data files therefore produce the same
  bytes outside the `run` record described below, under the conditions of
  [`runtime-model.md`](runtime-model.md#reproducibility).

<a id="schema-identification"></a>
## Schema identification

Calculation inputs and outputs begin with their schema record; see the
[converter request exception](#converters). The current versions are
`mahoqc-input` 2 and `mahoqc-output` 3. The [M4 migration](symmetry.md#coordinated-migration)
also upgrades embedded echoes and archived guesses. Only the current versions
are accepted, including for SCF file restart.

```json
{ "schema": { "name": "mahoqc-input", "version": 2 } }
```

`name` is `mahoqc-input` or `mahoqc-output`. `version` is an integer that
increases whenever a document valid under the old version would be read
differently, or rejected, under the new one. An executable accepts exactly one
version. A migration tool converts documents between consecutive versions, as
required by [`regressions/README.md`](../../regressions/README.md); it migrates the
inputs of the regression cases and of the samples under
[`samples/`](../../samples/README.md).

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
is a two-element array of real and imaginary part. An inline array of real
elements omits `complex`; a side-car description always states it.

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
a unit. An array quantity without a unit that a module writes as a quantity, such as
the overlap matrix, has the unit name `dimensionless`
([`units-and-constants.md`](units-and-constants.md#unit-names)).

<a id="input-document"></a>
## Input document

```json
{
  "schema": { "name": "mahoqc-input", "version": 2 },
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
| `system` | Geometry, total charge, spin multiplicity | This document and [`system.md`](system.md) |
| `method` | Method name and its options | The design document of each method module |
| `symmetry` | Optional object; SCF defaults to enabled. Standalone accepts geometry and subgroup requests. Other programs pass it through. | [Symmetry](symmetry.md#input-and-catalogue-discovery) |
| `basis` | Basis set selection, where the method uses one | [`integrals.md`](integrals.md#input-document) ("Input document") and [`basis.md`](basis.md) (M2) |
| `ci` | Required for `mahoqc-ci` only in v2; v3 retains HF and adds `results.ci`, optional `results.ci_integrals` and CI thresholds | [CI contract](ci.md#executable-contract) |
| `mp2` | Optional `frozen_core` and `memory_mib` integers for `mahoqc-mp2` and, since M10, `mahoqc-mp2-gradient`; additive in v2, with HF plus `results.mp2` and MP2 thresholds in v3. Since M10 `method.name` may be `rohf` there, with [additional members](mp2.md#rohf-contract) of `results.mp2`; the versions stay | [MP2 contract](mp2.md#executable-contract-owner) |
| `mp2_gradient` | Optional object with `max_iterations` and `density`, for `mahoqc-mp2-gradient` (M10, part D), together with `mp2` and the threshold name `mp2_response`; additive in v2, with `results.mp2`, the gradient members and `results.mp2_gradient` in v3. Every other program refuses it as an unknown key. Part E adds the optional key `method.correlation` to `mahoqc-optimize` and `mahoqc-frequencies` and, with the value `"mp2"`, `mp2`, `mp2_gradient.max_iterations` and `numerics.thresholds.mp2_response`; `mp2_gradient.density` is refused there and does not enter the echo. Without `"mp2"` all of them are unknown keys there too. The members that both programs add to v3 are in the [table of the output](mp2-gradients.md#path-output) | [MP2 gradient contract](mp2-gradients.md#mp2-gradient-program), [paths](mp2-gradients.md#paths) |
| `cc` | Optional object for `mahoqc-cc` and, since M11, `mahoqc-cc-gradient`, and without `model` for `mahoqc-optimize` and `mahoqc-frequencies` with `method.correlation` `"ccsd"` or `"ccsd(t)"`; additive in v2, with HF plus `results.cc` and CC thresholds in v3 | [Coupled-cluster contract](cc.md#executable-contract) |
| `cc_gradient` | Optional object with `max_iterations` and `density`, for `mahoqc-cc-gradient` (M11, part E), together with `cc` and the threshold names `cc_multipliers` and `cc_response`; additive in v2, with `results.cc`, the gradient members and `results.cc_gradient` in v3. Every other program refuses it as an unknown key, but since part F `mahoqc-optimize` and `mahoqc-frequencies` with these two values of `method.correlation` accept it without `density` | [Coupled-cluster gradient](cc-gradients.md#program), [paths](cc-gradients.md#paths) |
| `gausslet` | Required for `mahoqc-gausslet-scf` only (G4); additive in v2, with the threshold name `gausslet_residual`, results of its own and no change of v3. That program refuses `basis` and `symmetry` | [Gausslet program](gausslet-executable.md#input) |
| `gausslet_mp2` | Required for `mahoqc-gausslet-mp2` only (G5); additive in v2, with results of its own, no threshold name and no change of v3. That program refuses `method`, `basis` and `symmetry`: determinant and basis are those of the output document that the section names | [Gausslet MP2 program](gausslet-mp2.md#program) |
| `gausslet_cc` | Required for `mahoqc-gausslet-cc` only (G6); additive in v2, with results of its own, no threshold name and no change of v3. That program refuses `method`, `basis` and `symmetry`, as `mahoqc-gausslet-mp2` does, whose output document the section names | [Gausslet CC program](gausslet-cc.md#program) |
| `optimization`, `frequencies` | Optional objects accepted only by their respective drivers | [Gradient applications](gradients.md#input-documents) |
| `numerics` | Scalar type, precision for `mpfr`, thread count, thresholds | This document and [`scalar-types.md`](scalar-types.md) |
| `output` | Where side-car files are written and when | This document and [`side-car-format.md`](side-car-format.md) |

A section is added to the schema only when the module that reads it is designed.
`schema`, `system`, and `numerics` are required. `method` and `basis` are
optional at the common envelope level; `io` checks that each is an object
when present. `mahoqc-system` and `mahoqc-integrals` pass through `method` and
echo it as given. `mahoqc-system` also passes through `basis`, while
`mahoqc-integrals` requires it and reads it through the `basis` module (see
[its input design](integrals.md#input-document)). For M3,
[`mahoqc-scf`](scf.md#input-document) requires both objects and echoes a
validated, defaulted `method`, rewriting a file restart to an
[archived restart record](scf.md#replay-from-the-new-output).

### System

`geometry` is described below. `charge` and `multiplicity` are required
integers without defaults; the multiplicity is at least 1. Further checks
belong to the `system` module ([`system.md`](system.md#validation-and-errors)):
whether each element symbol denotes an element, whether two nuclei coincide,
and whether charge and multiplicity are consistent with the electron count.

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

- the number of atoms is a decimal integer of at least 1, without sign or
  leading zeros; a file with zero atoms is an error;
- the comment line may hold any text and is not checked;
- spaces and tabs may precede the first field and follow the last field of the
  first line and of an atom line;
- a line ends with a line feed, optionally preceded by a carriage return; the
  last line may lack its line end;
- lines that are empty or hold only white space are permitted after the last
  atom and nowhere else;
- an element symbol is written as in the periodic table, with an upper-case
  first letter and a lower-case second letter;
- a coordinate follows the number grammar of JSON, with an optional leading
  plus sign.

<a id="numerics"></a>
### Numerics

`scalar_type` is one of the names in [`scalar-types.md`](scalar-types.md). It
has no default and is required. `precision_bits` is given only for `mpfr` and
defaults to 256. The input reader accepts integers from 256 through 65536
inclusive and reports `invalid_input` at `numerics.precision_bits` outside
that range. The upper bound limits the memory and time cost of `mpfr` runs
before the process establishes its numerical context.
`threads` is the number of threads the linear-algebra back ends
use and defaults to 1. Thresholds are optional; the defaults are functions of
the precision, and the values in effect are echoed in the output. Each
executable's design lists its accepted threshold names; the common reader
checks the names as part of the envelope and reads the values as positive
finite decimals at the stage specified by the executable's design. An
executable with no input thresholds accepts only an empty threshold object
and echoes `{}`.

<a id="output-options"></a>
### Output options

```json
{ "output": { "directory": "results", "prefix": "water", "inline_limit": 1024 } }
```

- `directory` is where side-car files are written. It is a nonempty relative
  path without a `..` component, resolved against the input directory (the
  current directory when the input arrives on standard input). An absolute
  path, a path with a `..` component, and the empty string are errors. It
  defaults to `.`, the input directory. The directory must exist; MahoQC does
  not create it. At output time every executable reports a missing or
  unwritable directory as `io_failure` at `output.directory`, even when all
  results are inline. This check does not apply to a restart source read
  from an earlier run.
- `prefix` begins the name of every side-car file. It must be a plain file name
  as defined in [`side-car-format.md`](side-car-format.md#names-and-location):
  nonempty, only the ASCII letters, digits, `_`, `-`, and `.`, and not beginning
  with `.`. It defaults to the name of the input file without its extension.
  When that name is not a plain file name or not valid UTF-8 and `prefix` is not
  given, the input is rejected with `invalid_input` at `output.prefix`, and the
  message asks for `output.prefix` to be set. The prefix must be given when the
  input arrives on standard input and a side-car file is written.
- `inline_limit` is the largest number of elements of an array that is written
  inline. It defaults to 1024.

The echo of the input in the output document records `output.directory` as
given, not resolved. The `file` member of a side-car description is a name in
that directory. A reader therefore finds a side-car file at
`<input directory>/<output.directory>/<file>`, relative to the directory of the
input file the output was computed from.

## Output document

Envelope of an output document (`mahoqc-output` version 3):

```json
{
  "schema": { "name": "mahoqc-output", "version": 3 },
  "status": "success",
  "provenance": {
    "program": "mahoqc-system",
    "version": "20261224-m008-dev",
    "source_revision": "…",
    "compiler": "…",
    "libraries": { "c_library": "…", "blas_lapack": "…" },
    "processor": "…",
    "scalar_type": { "name": "binary64", "precision_bits": 53, "rounding": "nearest_even" },
    "constants_set": "CODATA2022",
    "data_files": [],
    "threads": { "linear_algebra": 1 }
  },
  "input": { },
  "thresholds": { },
  "results": { },
  "warnings": [],
  "run": { "started": "…", "wall_time": { "value": 1.2e+00, "unit": "second" }, "data_directory": null }
}
```

| Section | Content |
| --- | --- |
| `status` | `success` or `error` |
| `provenance` | Everything that determines the numbers: program, version, source revision, compiler, the libraries in use with their versions (C library, BLAS and LAPACK, and, when enabled, GMP, MPFR, MPC, gmpfrxx_mkII, MPLAPACK), processor model, scalar type with its numerical context, constants set, data files read (from version 2, M2 part C, below), thread counts |
| `input` | The complete input after defaults are filled in and referenced files are read, so the output and its side-cars suffice to repeat the calculation with the recorded data and numerical context. Every input number is echoed with its decimal text and unit; the contents of a referenced XYZ file are echoed as an inline geometry. [SCF restart](scf.md#replay-from-the-new-output) echoes the descriptors of local, checksummed copies of the starting coefficient side-cars, not a reference to a prior run. |
| `thresholds` | Every threshold in effect |
| `results` | The results, as quantities; defined by each method module |
| `warnings` | Conditions that did not stop the calculation, each a message string |
| `run` | Values that differ between identical runs: start time and timings |

<a id="provenance"></a>
### Provenance

- `version` is the [version text](#version-text) of the build.
- `source_revision` is the Git commit of the source tree at build time, with
  `-modified` appended when the working tree had uncommitted changes (or its
  status could not be read), and `"unknown"` without Git or outside the top
  level of a Git work tree ([`source_revision.cmake`](../../cmake/source_revision.cmake)).
- `libraries` has the members `c_library` and `blas_lapack`, and, when the build
  enables them, `gmp`, `mpfr`, `mpc`, `gmpfrxx_mkii` (the key of gmpfrxx_mkII,
  in lower case as keys are), and `mplapack`. The value of `mplapack` is the
  package version followed by the source revision,
  `"<version> (revision <revision>)"`, the revision being the build setting of
  [`architecture.md`](architecture.md#external-numerical-dependencies).
- The `blas_lapack` description and the thread count of the BLAS and LAPACK
  library are supplied by the executable, which links `linalg`; `io` does not
  depend on `linalg`.
- `processor` is the model name of the first processor in `/proc/cpuinfo` on
  Linux.
- `scalar_type` has the members `name`, `precision_bits`, and `rounding`, and,
  for `mpfr`, `exponent_minimum` and `exponent_maximum`, the exponent range of
  the numerical context ([`runtime-model.md`](runtime-model.md#numerical-context),
  rule 6).
- `threads.linear_algebra` is the thread count of the back end the scalar type
  uses: that of the BLAS and LAPACK library for `binary32` and `binary64`, and
  1 for the serial MPLAPACK back ends.
- A string that cannot be determined is written `"unknown"`; a number that
  cannot be determined, and every member that depends on a scalar type not yet
  known, is `null`.
- `data_files` (M2 part C, adopted by the owner on 2026-12-10;
  [`basis.md`](basis.md#output-record)), placed after `constants_set` and
  before `threads`, lists the external data files the run read and verified
  against their provenance records, in the order read, and is `[]` when it
  read none. An entry has the members `kind`, `name`, `file`, and `sha256`,
  followed by members of its kind; for a basis set, `kind` is `basis_set`,
  `name` the MahoQC name, `file` the file name in the data directory,
  `sha256` the SHA-256 of the bytes read, and `bse_name` and `bse_version`
  the name and version stated by the Basis Set Exchange. For `isotope_masses`
  the four common members suffice; the digest is pinned by the reader and
  checked against the [isotope record](gradients.md#isotope-mass-data) offline.
  For `gausslet_line` (G4) they suffice too; its bytes are [part of the program](gausslet-executable.md#line-data) and not read from a file.
  `mahoqc-gausslet-mp2` (G5) lists the output document that it read, `gausslet_reference`, and each file of it, `gausslet_reference_file`, with the same four members. The document has no digest to be compared with; it is entered when what it says about its run is [accepted](gausslet-mp2.md#implementation-c).
  `mahoqc-gausslet-cc` (G6) lists before these the output document of `mahoqc-gausslet-mp2`, `gausslet_space`, and its files, `gausslet_space_file`; the digest that this document has for its reference is [compared](gausslet-cc.md#implementation-b).
  The directory is not
  recorded here, because the numbers do not depend on it. Every executable
  writes the member, in success and error documents: after a failure it
  lists the files verified before the failure, and it is `[]` when the
  failure precedes the reading of the input
  ([`basis.md`](basis.md#output-record), approved by the owner on
  2026-12-10).
- **Output schema version (decided by the owner on 2026-12-10).** The
  rule of [Schema identification](#schema-identification) requires a new
  version, because a document without `provenance.data_files` and
  `run.data_directory` is rejected under the new definition. With these
  members the M2 output schema became `mahoqc-output` version 2; `mahoqc-input`
  stayed at version 1 until M4. `tools/migrate-schema.py` migrates every self reference
  from version 1 to version 2 by adding `"data_files": []` to `provenance`
  and `"data_directory": null` to `run`, which moves and changes no number,
  as [`regression-harness.md`](regression-harness.md#migration) and
  [`regressions/README.md`](../../regressions/README.md) require.

The `run` record has the members `started`, the start time in UTC to the second
in the form `YYYY-MM-DDThh:mm:ssZ`, and `wall_time`, a quantity in the unit
`second` ([`units-and-constants.md`](units-and-constants.md#unit-names)).
From `mahoqc-output` version 2 (M2 part C; [`basis.md`](basis.md#output-record)),
a third member, `data_directory`, is the data directory the run read, as
`{ "path": "<path>", "source": "environment" }` or with the source
`executable` ([`basis.md`](basis.md#finding-the-data-directory)), or `null`
when the run determined none; an error document carries it as well.

Comparison tools ignore the `run` record. Replay requires the same build,
input, verified data and numerical context, including backend and thread
settings, and the archived starting side-cars for an SCF restart. The data
directory is chosen outside the input ([`basis.md`](basis.md#finding-the-data-directory));
`provenance.data_files` records the identity of the data actually used.
The [runtime reproducibility limits](runtime-model.md#reproducibility) and
[SCF branch limits](scf.md#reproducibility-and-deferred-work) still apply:
this is not a promise of bitwise agreement across backends or of the same
determinant at a cross-class degeneracy.

<a id="version-text"></a>
### Version text

Decided by the owner on 2026-12-24. Builds of source revisions that predate this
change write the constant `0.0.0`, whatever the date of the build or of the document.

`provenance.version` is `YYYYMMDD-mNNN` or `YYYYMMDD-mNNN-dev`:

- `YYYYMMDD` is the date, in UTC, of the commit the build was made from: the
  committer date, not the author date and not the date of the build. It is the
  commit of `source_revision`. When that commit or its date cannot be
  determined, the date is the word `unknown` (`unknown-m008-dev`); without Git
  or outside the top level of a Git work tree both members are therefore
  unknown.
- `mNNN` is the milestone of [`ROADMAP.md`](../../ROADMAP.md) in three digits.
- `-dev` follows until the milestone is closed.

The milestone and `-dev` are stated in one line of the top-level
[`CMakeLists.txt`](../../CMakeLists.txt): `set(MAHOQC_MILESTONE mNNN-dev)` in
development and `set(MAHOQC_MILESTONE mNNN)` once the milestone is closed. The date and the
revision are determined together at build time by
[`source_revision.cmake`](../../cmake/source_revision.cmake), so that they
follow commits made after configuration, and do not depend on the time zone or
locale of the host.

The version text repeats neither the commit nor `-modified`: `source_revision`
identifies the source. Two commits of one UTC day with the same milestone and the same
development state have the same version text.
A program must not interpret version texts as numbers or use them to decide
whether a document can be read; the schema version does that. The regression harness does not
compare the versions of two producers, and stored references keep the text of their producer.
A migration of a document copies the member, and its structural check refuses a changed one;
that check is of one document before and after migration, not of two producers.

**Form shown to people.** Where a program shows its version to a person, it
writes the version text and, in parentheses, the first seven digits of the
commit, with `-modified` if `source_revision` has it, or `unknown`:

```text
20261224-m008-dev (cf2ad69)
20261224-m008-dev (cf2ad69-modified)
unknown-m008-dev (unknown)
```

Every executable prints this form after its name for the option
[`--version`](runtime-model.md#version-option) (M9 part F).

**Tag.** The Git tag of a closed milestone is the version text of its closing
commit, for example `20261231-m008`
([closing a milestone](../../ROADMAP.md#closing-a-milestone)).

The output schema stays at version 3: the member, its place and its type, a string, are
unchanged, no document valid before is rejected or read differently, and
no other member changes ([Schema identification](#schema-identification)).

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

Validation and calculation errors precede publication of success files,
including restart archives. A late I/O error can leave complete individual
files, including replacements, without a complete set. See the
[per-file publication rule](side-car-format.md).

The `location` of an error in the input document is a path of keys joined by
dots, with array indices from zero in brackets, for example
`system.geometry.atoms[1].position[2]`. Keys cannot contain dots or brackets, so
the path is unambiguous. The document as a whole is `(document)`. A JSON syntax
error is located as `line L, column C`, counting from 1. An error inside a
referenced XYZ file is located at `system.geometry.file`, and its message names
the file, the line, and the column. An error without a location has `null`.

A message that would quote bytes that are not valid UTF-8 has each such byte
replaced by U+FFFD, the replacement character, so that the error document is
valid JSON. Control characters quoted from the input are shown as escapes such
as `\r` and `\x1B`.

<a id="converters"></a>
## Converters

The [FCIDUMP converter](ci.md#ci-part-f) accepts an **unversioned** request
with `source`, `file` and optional `species`, not a v2 calculation input
(clarified in implementation (M7 part F)). It reads a successful v3 CI
archive and emits v3 output echoing that request, with empty `thresholds`
and `results.fcidump` on success. Neither schema version changes.

When the QCSchema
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
