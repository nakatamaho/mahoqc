# Regression suite

Inputs and reference results that every later change must keep reproducing.

## Layout

| Path | Content |
| --- | --- |
| `molecules/` | Geometries only, one XYZ file per system, each with a provenance record |
| `M<6-digit milestone>/` | The cases of one milestone: `M000000` for M0, `M000001` for M1, `M000012` for M12 |
| `G<6-digit milestone>/` | The cases of one milestone of the [gausslet line](../ROADMAP.md#gausslet-line): `G000004` for G4 |
| `M<6-digit milestone>/<case>/` | One case: a molecule reference, the method and settings, and the reference results |

A case belongs to the milestone whose directory holds it; there is no separate
list. The directory name is `M` and the milestone number padded to six digits, so
that `ls` lists the milestones in order; [`ROADMAP.md`](../ROADMAP.md) and the
CTest labels keep the short names M0, M1, .... A case belongs to the first
milestone that needs it and is never moved to a later one. A case name is unique
across all milestone directories. A milestone directory without a case holds
only a `README.md` (Git does not keep an empty directory). Nothing else belongs
at the top level: `tools/check-regression-files.py` reports any other entry.
No symbolic link belongs anywhere under `regressions/`; the tools report a link
and never follow it. Entries whose name begins with `.`, such as `.gitkeep` and
`.DS_Store`, are ignored at every level.

A geometry is stored once in `molecules/` and referenced from cases; it is never
copied. Milestones are cumulative: a milestone passes only if the cases of its
own directory and of every lower-numbered milestone directory pass. For the
gausslet line: a G milestone passes only if its cases, those of every lower G
milestone and those of every M milestone in the tree pass. An M milestone does
not need the G cases (owner decision, 2026-12-29).

Geometries are stored as XYZ files, with coordinates in angstrom. The comment
line of the file names the system; the provenance record is a separate file next
to it. Cases and reference results follow the input and output schema defined in
milestone M0, and a case refers to its geometry by the path of the XYZ file,
`../../molecules/<name>.xyz`.

Example inputs for users are kept apart, in [`../samples/`](../samples/README.md);
they carry no reference values.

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

A case may instead expect, for a stated scalar type, an error document of a
stated kind and location whose message contains stated fragments, when the
specification requires the program to refuse the calculation in that type. No
self reference is stored for such a type; the expectation is written in the
comparison specification
([Expected errors](../docs/design/regression-harness.md#expected-errors)).

## Comparison

Results are compared as numbers, quantity by quantity, with a tolerance that is
stated per quantity and justified. Integer results, such as electron counts,
are compared exactly, with no tolerance. Provenance fields are ignored.

## When the specification changes

| Change | Inputs | Self references |
| --- | --- | --- |
| Format only (names, structure, unit labels) | Migrated by the migration tool in the same commit | Migrated by the tool; every number must be bit-identical |
| Numbers change (constants, algorithm, defaults) | Updated if needed | Regenerated; the commit states the cause and the size of the change |

One exception to "Regenerated": if a change moves the numbers only by rounding and
every comparison passes with the stored self references, these are kept; the
commit still states the cause and the size. An external reference never follows a change.

Every input and reference file carries the schema version. The checks reject a
file whose version is not the current one, so a missed migration fails loudly.
