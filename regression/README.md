# Regression suite

Inputs and reference results that every later change must keep reproducing.

## Layout

| Path | Content |
| --- | --- |
| `molecules/` | Geometries only, one XYZ file per system, each with a provenance record |
| `cases/` | One directory per case: a molecule reference, the method and settings, and the reference result |
| `milestones/` | One list per milestone naming the cases that milestone must pass |

A geometry is stored once in `molecules/` and referenced from cases; it is never
copied. Milestone lists are cumulative: a milestone passes only if its own list
and the lists of all earlier milestones pass.

Geometries are stored as XYZ files, with coordinates in angstrom. The comment
line of the file names the system; the provenance record is a separate file next
to it. Cases and reference results follow the input and output schema defined in
milestone M0, and a case refers to its geometry by the path of the XYZ file.

## Provenance of molecules

Each geometry records where it comes from: an experimental structure with its
verified reference, a published data set with its verified reference, or a
construction rule stated in the file. Geometries are not taken from the files of
another quantum chemistry program.

## Reference results

Two kinds are kept apart.

- **External reference**: a value from the literature or from a black-box run of
  another program, recorded with the program, version, input, and units as
  required by [`SOURCE_INDEPENDENCE.md`](../SOURCE_INDEPENDENCE.md). It is never
  edited to follow a MahoQC change.
- **Self reference**: an earlier MahoQC result, recorded with the commit, scalar
  type, and constants set that produced it. It detects unintended changes and is
  not verification evidence.

## Comparison

Results are compared as numbers, quantity by quantity, with a tolerance that is
stated per quantity and justified. Provenance fields are ignored.

## When the specification changes

| Change | Inputs | Self references |
| --- | --- | --- |
| Format only (names, structure, unit labels) | Migrated by the migration tool in the same commit | Migrated by the tool; every number must be bit-identical |
| Numbers change (constants, algorithm, defaults) | Updated if needed | Regenerated; the commit states the cause and the size of the change |

Every input and reference file carries the schema version. The checks reject a
file whose version is not the current one, so a missed migration fails loudly.
