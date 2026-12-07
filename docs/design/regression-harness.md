# Regression harness

Status: Draft design for milestone M0. The rules of
[`regression/README.md`](../../regression/README.md) are decided. The file
layout and tools below are a proposal, and the questions in
[Open questions](#open-questions) are undecided.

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
      external-reference.json       values from the literature or other programs
  milestones/
    M3.json                         the cases milestone M3 must pass
```

A case is named `<method>-<molecule>-<variant>`, in lower case with hyphens. Its
`input.json` refers to the geometry by relative path and never copies it.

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
  "quantities": [
    {
      "path": "results.total_energy",
      "tolerance": { "kind": "convergence", "absolute": 1e-9, "unit": "hartree" },
      "justification": "Ten times the energy convergence threshold of the input"
    }
  ]
}
```

Each entry names one result by its path in the output document and gives its
tolerance. The tolerance states its kind, as required by
[`scalar-types.md`](scalar-types.md), and a justification. A result that is not
listed is not compared.

### Self reference

A self reference is a complete MahoQC output document, stored as written, without
its `run` record. Its provenance record states the source revision, scalar type,
and constants set that produced it. There is one file per scalar type; the
`binary64` file is required for every case.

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

The tools live in `tools/` and are registered with CTest. Each case is one CTest
test, labelled with its milestone and with `fast` or `slow`.

## Comparison rules

- Values are compared as exact decimal numbers, not after conversion to
  `double`, so comparisons work for every scalar type.
- A value passes when its distance from the reference is within the stated
  tolerance. Agreement with a self reference and agreement with an external
  reference are reported separately.
- A comparison of a binary64 result with a higher-precision self reference of
  the same case measures the rounding error of the binary64 run. It is reported
  as such and is not a verification of the algorithm.
- A missing result, a result with a different unit, or a result with a different
  shape is a failure, not a skipped comparison.

## Updating references

A self reference is regenerated only by `update-reference`. The tool prints the
largest absolute and relative change of every compared quantity. The commit that
contains the regenerated file states the cause of the change and includes that
report. An external reference is never regenerated; it changes only when its
source is replaced, and the commit says why.

## Migration

When the schema version changes, `migrate-schema` rewrites every file in the
same commit. The tool then verifies that every number in every self reference is
identical, digit for digit, before and after. A change that also alters numbers
is made in two commits: the migration first, the numerical change second.

<a id="open-questions"></a>
## Open questions

1. **Language of the tools.** Python, like the existing checkers, or C++.
2. **Raw output of other programs.** Whether the complete output file of a
   black-box run is stored next to the extracted values, or only the values and
   the input.
3. **Self references for other scalar types.** Whether `binary32` and `mpfr`
   self references are required for every case, or only for selected cases.
4. **Fast and slow.** The time limit that separates the two labels.
