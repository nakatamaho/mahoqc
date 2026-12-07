# Regression harness

Status: Draft design for milestone M0. All questions raised in drafting are
decided. The document becomes normative when the tools implement it.

This document specifies the files under `regression/` and the tools that run,
compare, update, and migrate them.

## Files

```text
regression/
  molecules/
    water.xyz                       geometry, angstrom
    water.provenance.json           where the geometry comes from
  cases/
    hf-water-sto3g/
      input.json                    a mahoqc-input document
      comparison.json               which results are compared, with tolerances
      self-reference.binary64.json  an earlier MahoQC output, one per scalar type
      self-reference.binary64/      its side-car files, when it has any
      self-reference.mpfr-256.json  the same for mpfr at 256 bits
      external-reference.json       values from the literature or other programs
      external/                     the inputs written for other programs
  milestones/
    M3.json                         the cases milestone M3 must pass
```

A case is named `<method>-<molecule>-<variant>`, in lower case with hyphens. Its
`input.json` refers to the geometry by relative path and never copies it.

### Case input

The `input.json` of a case is a `mahoqc-input` document with these
restrictions, which `check-regression-files` enforces:

- `numerics.scalar_type` is `binary64`, and `numerics.precision_bits` is absent;
- `numerics.threads` is absent or 1;
- `system.geometry` is `{ "file": … }`, naming an `.xyz` file in `molecules/`;
- `output.directory`, when given, follows the rule of
  [`input-output-schema.md`](input-output-schema.md#output-options): a nonempty
  relative path without a `..` component. A case whose input breaks this rule is
  not run.

### Molecule provenance

```json
{
  "schema": { "name": "mahoqc-molecule-provenance", "version": 1 },
  "kind": "constructed",
  "description": "Water with an O-H distance of 0.96 angstrom and an H-O-H angle of 104.5 degrees",
  "reference": null
}
```

`kind` is `experiment`, `literature`, or `constructed`. For the first two,
`reference` is the anchor of a verified entry in
[`bibliography.md`](../references/bibliography.md). For a constructed geometry,
`description` states the construction completely.

### Comparison specification

```json
{
  "schema": { "name": "mahoqc-comparison", "version": 1 },
  "program": "mahoqc-hf",
  "speed": "fast",
  "quantities": [
    {
      "path": "results.total_energy",
      "tolerance": {
        "kind": "convergence",
        "unit": "hartree",
        "absolute": { "binary64": 1e-9, "binary32": 1e-3, "mpfr-256": "1e-60" }
      },
      "justification": "Ten times the energy convergence threshold in effect for each scalar type"
    }
  ]
}
```

Each entry names one result by its path in the output document and gives its
tolerance. The tolerance states its kind, as required by
[`scalar-types.md`](scalar-types.md), and a justification. It is given per scalar
type, because one value cannot serve types of different precision; a case is run
only for the types it lists. A result that is not listed is not compared.

`program` names the executable that runs the case, `mahoqc-<module>`; in a CTest
build it is the CMake target of that name. `speed` is `fast` or `slow`; it is
declared by the case, and a run of a `fast` case that takes longer than 10
seconds is reported by `run-regression` with a warning.

The rules of a tolerance:

- `kind` is `floating_point`, `algorithmic`, or `convergence`;
- `absolute`, `relative`, or both are given, each a map from scalar type to a
  nonnegative decimal number (a JSON number or a string holding one). When both
  are given, both bounds must hold;
- arrays are compared element by element, and every element must pass; the
  distance of a complex value is the modulus of the difference; for the relative
  bound, the distance is measured against the modulus of the reference element;
- a distance exactly on the bound passes;
- the scalar types a case is run for are the keys of its tolerance maps. Every
  quantity lists the same types, and `binary64` is one of them;
- the keys are scalar type tags: `binary32`, `binary64`, `binary128`, and
  `mpfr-<bits>` with at least 256 bits. A tag such as `mpfr-256` contains a
  hyphen, which the key grammar of
  [`input-output-schema.md`](input-output-schema.md) does not allow; the files of
  the harness are exempt from that grammar;
- `unit` must equal the unit of the compared result;
- the compared path must address a quantity, an object with a `unit`, in the
  output; anything else is a failure.

The `input.json` of a case names `binary64`. To run the case for another type,
the harness replaces `numerics.scalar_type` and `numerics.precision_bits` and
changes nothing else. The numbers in the example above only illustrate the form.

### Self reference

A self reference is a complete MahoQC output document, stored as written, without
its `run` record. Its provenance record states the source revision, scalar type,
and constants set that produced it. There is one file per scalar type; the
`binary64` file is required for every case. The file of an `mpfr` run carries
the precision in its name.

Every scalar type a case lists has a self reference. `check-regression-files`
reports a listed type without one, and `run-regression` fails that type. An
external reference is compared in addition to the self reference and never
replaces it.

The side-car files of `self-reference.<tag>.json` are stored in the directory
`self-reference.<tag>/` next to it, under the names the output gave them.

A self reference is byte for byte in the layout the io writer produces (two
spaces of indentation, one member or element per line, numbers as their text),
so a hand edit is detected. It is written only by `update-reference`.

The echoed `input` of a self reference must equal the input of the case for its
scalar type: the case input after the scalar-type substitution, completed as
[`input-output-schema.md`](input-output-schema.md) ("Output document") states for the
echo, that is, with defaults filled in (`numerics.threads`,
`numerics.thresholds`, `numerics.precision_bits` for mpfr, and every member of
`output`, the prefix being `input` for the `input.json` of a case) and the XYZ
file read and echoed as an inline geometry in angstrom with the decimal text of
the file. `update-reference` refuses an output whose echo differs, and
`check-regression-files` reports such a self reference.

### External reference

```json
{
  "schema": { "name": "mahoqc-external-reference", "version": 1 },
  "sources": [
    {
      "kind": "program",
      "program": "…",
      "version": "…",
      "date": "…",
      "input": "external/program-name/input.txt",
      "quantities": [
        { "path": "results.total_energy", "value": "…", "unit": "hartree", "digits_reported": 10 }
      ]
    }
  ]
}
```

`kind` is `program` or `literature`. A program source is a black-box run under
[`SOURCE_INDEPENDENCE.md`](../../SOURCE_INDEPENDENCE.md): it records the program,
its version, the input MahoQC developers wrote for it, and the numbers it
printed. A literature source records the bibliography anchor and the table or
equation the value comes from. Values are stored as decimal text, as printed.

The rules of an external reference:

- a program source has `program`, `version`, `date`, `input` (a path below the
  case directory, by convention in `external/`, that must exist), and
  `quantities`; a literature source has `reference` (an anchor of
  [`bibliography.md`](../references/bibliography.md)), `location`, and
  `quantities`;
- a value is a real scalar, written as decimal text in a string;
- `digits_reported` is the number of significant digits of the value as
  printed, trailing zeros included, and must agree with the text;
- every quantity is listed in `comparison.json`, and is compared under the
  tolerance given there for the scalar type of the run;
- the bound is that tolerance widened by exactly half a unit in the last
  printed digit of the value, and by nothing more. For every scalar type the
  case lists, that half unit must not exceed the tolerance: the absolute bound,
  and the relative bound times the magnitude of the value. A value printed more
  coarsely cannot verify a run of that type; `check-regression-files` reports it,
  and `run-regression` fails every run of the case;
- a failure of an external comparison fails the test.

### Milestone list

```json
{ "schema": { "name": "mahoqc-milestone", "version": 1 }, "milestone": "M3", "cases": ["hf-water-sto3g"] }
```

## Tools

| Tool | Purpose |
| --- | --- |
| `run-regression` | Runs the cases of a milestone and of all earlier milestones, and compares each output with its references |
| `compare-output` | Compares one output document with one reference under a comparison specification |
| `update-reference` | Regenerates a self reference and reports, per quantity, how much it changed |
| `migrate-schema` | Converts every input, reference, and comparison file from one schema version to the next |
| `check-regression-files` | Verifies that every file is valid and at the current schema version, and that every case is listed in a milestone |

The tools live in `tools/` and are registered with CTest. Each pair of a case
and a scalar type is one CTest test, labelled with its milestone and with `fast`
or `slow`. Regression runs use one thread
([`runtime-model.md`](runtime-model.md#threads)).

Every tool exits with 0 on success, 1 on a failure or a refused operation, and 2
on a usage error. A failure to read a value, including a malformed number or a
side-car file that cannot be decoded, is reported as a failure with exit 1 and
never as an uncaught exception.

### Case names on the command line

`--case` names a case, never a path. `run-regression`, `update-reference`, and
`check-regression-files` reject a name that does not follow the case-name
pattern as a usage error, and a name that is not an entry of `cases/` as a
failure.

### Running a case

A case is run for one scalar type in the scratch directory
`<work>/<tag>/<case>/`, which mirrors the tree: `molecules/` is copied, and the
input for the scalar type is written to `cases/<case>/input.json`, so that the
relative path of the geometry and the default prefix of side-car files are those
of the case. The output directory the input names is created there. Before the
scratch directory of an earlier run is removed, its resolved path must lie
strictly inside the resolved work directory; otherwise the run is refused and
nothing is removed.

The program is run with one thread: the thread variables of OpenMP and of the
common BLAS and LAPACK libraries are set to 1. The output must record
`provenance.threads.linear_algebra` as 1; any other count, `null`, or a missing
record fails the run. The exit status must agree with the document: 0 with
`success`, nonzero with `error`. A run fails when the output states another
scalar type than the one requested.

### CTest registration

A test is named `regression:<case>:<tag>`, labelled `regression`, its milestone,
and its speed, and has a CTest `TIMEOUT` of 300 seconds for a `fast` case and
1800 seconds for a `slow` one. A scalar type is registered only when the build
enables it. The executable a case names is the CMake target of that name; when
the target does not exist, the test is registered and fails.

A listed case that cannot be loaded (for example, an invalid comparison
specification) is registered as the single test `regression:<case>:invalid`,
labelled `regression` and its milestone, which runs `check-regression-files` on
that case and fails; the other cases stay registered. When the regression files
cannot be listed at all (for example, a milestone list is invalid), the test
`regression:configuration-error` is registered in their place. It always fails
with the message of the listing and carries the label `regression` and the
label of every milestone list file. The test `regression-files`, which runs
`check-regression-files` on the whole tree, carries the label `regression`.

### Milestone lists

A milestone list names cases by their case names. Every case is listed in
exactly one milestone; lists are cumulative, so a milestone run covers its own
cases and those of every earlier milestone. A milestone list that names a case
that does not exist, and a case that no list names, are problems for
`check-regression-files`.

## Comparison rules

- Values are compared as exact decimal numbers, not after conversion to
  `double`, so comparisons work for every scalar type.
- A value passes when its distance from the reference is within the stated
  tolerance. Agreement with a self reference and agreement with an external
  reference are reported separately.
- A comparison of a binary64 result with a higher-precision self reference of
  the same case measures the rounding error of the binary64 run. It is reported
  as such and is not a verification of the algorithm. It is the only comparison
  between different scalar types: `run-regression` makes it for every binary64
  run, and `compare-output` treats any other pair of different scalar types as a
  usage error.
- A missing result, a result with a different unit, or a result with a different
  shape is a failure, not a skipped comparison.

### Numbers

- Every value becomes an exact rational number: decimal text exactly, and a
  binary side-car element exactly from its IEEE 754 interchange encoding.
- Before a comparison, an inline value of a binary type (binary32, binary64,
  binary128) is rounded to the type the document states, to nearest with ties
  to even, in exact rational arithmetic. The inline and the side-car form of
  the same value therefore compare equal. A value that rounds to infinity is a
  failure. An `mpfr` value is used as written.
- The decimal exponent written in a number in a regression file, an output
  document, or an mpfr side-car file is bounded: a value whose exponent exceeds
  100000 in magnitude is rejected as unsupported. The bound keeps every
  conversion finite; it lies far beyond any physical value.
- The number of digits of a value is not bounded, so mpfr values of any
  precision are read.
- An integer member (a schema version, a precision, a thread count, a
  dimension) has at most 19 digits, the range of a signed 64-bit integer;
  longer text is rejected.

### compare-output

`compare-output` compares one output with one self reference or external
reference. The side-car files of a reference named `self-reference.<tag>.json`
are read by default from the sibling `self-reference.<tag>/`. Those of any other
document are read from its directory joined with its echoed `output.directory`;
an echoed directory that breaks the rule of the case input is not used.
`--output-files` and `--reference-files` override these defaults.

## Updating references

A self reference is regenerated only by `update-reference`. The tool prints the
largest absolute and relative change of every compared quantity. The commit that
contains the regenerated file states the cause of the change and includes that
report. An external reference is never regenerated; it changes only when its
source is replaced, and the commit says why.

`update-reference` refuses, and writes nothing, when the output is not a
successful run of the requested scalar type, lacks a compared quantity, fails
the checks of a run, or echoes an input other than the case input for that
type. It writes the new JSON file and the new side-car directory to temporaries
in the case directory first. It then moves the old side-car directory aside,
moves the new one in, and replaces the JSON file last. If a step fails, the old
side-car directory is moved back, so the old JSON file and its side-car files
stay together, and the temporaries are removed.

## Migration

When the schema version changes, `migrate-schema` rewrites every file in the
same commit. The tool then verifies that every number in every self reference is
identical, digit for digit, before and after. A change that also alters numbers
is made in two commits: the migration first, the numerical change second.

The rules of a migration:

- one run migrates one schema from version N to N + 1. Every file of that
  schema must be at version N; otherwise nothing is changed;
- a migration declares a path map: the old path and the new path of every
  number it moves. An entry applies to its path and to everything below it. A
  number not covered by the map stays at its path;
- the numbers of every self reference, comparison specification, and external
  reference are compared path by path, outside the schema record: a JSON number
  by its text, and a string that follows the JSON number grammar by its text.
  A number that changes its text, disappears, appears, or moves without being
  declared refuses the migration. An external value is therefore unchanged
  digit for digit;
- for a self reference, every side-car description keeps its file name and
  SHA-256 at its mapped path, every side-car file must match its checksum, and
  the size and checksum of every side-car file are compared again after the
  files are written;
- files are rewritten in the layout of the io writer, so hand-written formatting
  of comparison and external-reference files is not kept;
- every new file is first written to a temporary file next to its original; only
  when all of them exist are they renamed over the originals. An error while
  writing is reported with exit 1 and leaves the original files;
- the current version of each schema is recorded in the tools
  (`CURRENT_VERSIONS`) and, for `mahoqc-input` and `mahoqc-output`, in the `io`
  module. After a migration, `migrate-schema` checks that the recorded version is
  the new one, or prints the step of raising it in the same commit.

## Choices made in drafting

| Topic | Decision |
| --- | --- |
| Language of the tools | Python. The tools are development aids; the MahoQC libraries and executables contain no Python and do not depend on it. |
| Output of other programs | Only the extracted values and the input written for the program are stored, not its complete output file. |
| Self references for other scalar types | `binary64` is required for every case. `binary32` and `mpfr` self references are kept for selected cases. |
| Fast and slow | A case that runs longer than 10 seconds is labelled `slow`. |
