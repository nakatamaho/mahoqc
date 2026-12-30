# Samples

Example inputs for users: each sample shows how to write the input of one
calculation and how to run it.

## Layout

| Path | Content |
| --- | --- |
| `M<6-digit milestone>/` | The samples of one milestone: `M000000` for M0, `M000001` for M1, `M000012` for M12 |
| `G<6-digit milestone>/` | The samples of one milestone of the [gausslet line](../ROADMAP.md#gausslet-line): `G000004` for G4; its content follows the same rules |
| `M<6-digit milestone>/<sample>/input.json` | The input, a valid `mahoqc-input` document |
| `M<6-digit milestone>/<sample>/README.md` | What the sample shows and how to run it |
| `M<6-digit milestone>/<sample>/<name>.xyz` | The geometry, when the input refers to an XYZ file |
| `G<6-digit milestone>/<sample>/reference-input.json` | Only for `mahoqc-gausslet-mp2` and `mahoqc-gausslet-cc`: the input of `mahoqc-gausslet-scf` that makes the reference; run it first |
| `G<6-digit milestone>/<sample>/space-input.json` | Only for `mahoqc-gausslet-cc`: the input of `mahoqc-gausslet-mp2` that makes the active space; run it second |

A sample belongs to the milestone whose directory holds it. The directory name
is `M` and the milestone number padded to six digits, so that `ls` lists the
milestones in order; [`ROADMAP.md`](../ROADMAP.md) keeps the short names M0, M1,
.... A sample belongs to the first milestone that needs it and is never moved to
a later one. A milestone directory without a sample holds only a `README.md`.

A sample name is lower-case words of letters and digits joined by hyphens, such
as `h2-inline-geometry`, and is unique across all milestone directories.

A sample is self-contained, so that a user can copy its directory and run it:
its geometry is inline or an XYZ file in the sample directory, referred to by
its plain file name. No symbolic link belongs anywhere under `samples/`: a link
is reported by `tools/check-samples.py` and never followed. Entries whose name
begins with `.`, such as `.DS_Store`, are ignored at every level. A sample carries no reference values; reference results
belong to the regression cases under [`../regressions/`](../regressions/README.md).

## Checks

- `tools/check-samples.py` (the CTest test `samples-files`) checks the naming and
  layout, the schema record of each input, its geometry file, and its
  `output.directory`.
- The CTest test `sample:<sample>` reads each input completely with the MahoQC
  reader (`io_check_input`, [`../modules/io/tests/check_input.cpp`](../modules/io/tests/check_input.cpp)).
  It is labelled `samples` and with the short name of its milestone, so that a
  milestone run covers its samples. As for the regression cases, a sample is
  registered only in a build that enables the scalar type its input requests.

The design is in [`../docs/design/regression-harness.md`](../docs/design/regression-harness.md),
"Samples".
