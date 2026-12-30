# `mahoqc-fcidump`

Verified at M10

Write an active-space Hamiltonian from a **successful CI calculation**.
This converter neither runs SCF nor reads FCIDUMP. There is no integrals-only
route. Run `mahoqc-ci` with `ci.write_integrals: true`, save its stdout as
`run.json`, then run `mahoqc-fcidump request.json > conversion.json` with
this request in the same directory (or pass it on stdin with `-`):

```json
{"source":"run.json","file":"FCIDUMP"}
```

<a id="input"></a>
## Input

The request is its own JSON object, **not** a calculation document.

| Key | Type and default | Meaning |
| --- | --- | --- |
| `source` | Required nonempty string | Path to the version-3 `mahoqc-ci` output, not its input. |
| `file` | Required nonempty string | New text file in an existing directory. Do not redirect stdout here. |
| `species` | String, defaults to the only returned blocking label | Required if several labels returned roots. Choose one `results.ci.roots[].label`, not `all` or a full-group name. |

The [water converter sample](../../samples/M000007/ci-fcidump/README.md)
shows both commands, including the stdin request.
Both paths are relative to the request directory (working directory on stdin)
unless absolute. The source's echoed `output.directory` is relative to the
**source document**. Save it beside the original calculation input, or adjust
that directory if relocating. Keep all decimal tokens intact. Replay needs
the source and integral files, with a new target name.

### What comes from the source

Do **not** repeat `schema`, `system`, `method`, `basis`, `symmetry`, `numerics`
or `output` in the request. The [CI echo](mahoqc-ci.md#input) carries
`schema.name`, `schema.version`, `system.charge`, `system.multiplicity` and
`system.geometry` (expanded `system.geometry.atoms` with
`system.geometry.atoms.element` and `system.geometry.atoms.position` and a
`system.geometry.unit`, not the original `system.geometry.file`). It also supplies `numerics.scalar_type`,
`numerics.precision_bits`, `numerics.threads`, `numerics.thresholds`,
`output.directory`, `output.prefix` and `output.inline_limit`. The build
must support that numerical context: real binary32, binary64, binary128 or
MPFR at the original precision. No down-conversion.

| Archive object | Required representation |
| --- | --- |
| Each `source` integral descriptor (`results.ci_integrals.one_body` and `results.ci_integrals.two_body`) | Side-car `file`, `unit` hartree, `shape` with two or four active dimensions, `element_type`, `precision_bits` for MPFR or `byte_order` for binary, `complex` false, `symmetry` none, `sha256`; not inline `values`. |

## FCIDUMP export

### Details

The `&FCI` namelist ends with `/`. `NORB` counts active spatial orbitals,
`NELEC` active electrons. `MS2` is **twice the projection**, possibly negative,
not necessarily twice the total spin. `ORBSYM` lists blocking codes plus one
in active order. `ISYM` similarly identifies the chosen root block. All are
1 with symmetry off. Remap before use with a different numbering convention.
The file describes the Hamiltonian, **not** a CIS/CISD truncation or a CI vector.

Each data line gives a decimal hartree value and four one-based indices.
Two-electron values use chemist order `(pq|rs)`, larger index first within
each pair and larger pair first, in increasing compound order. Next come the
lower triangle of the inactive Fock matrix with two trailing zeros and finally
the nuclear plus inactive energy with four zeros. The writer puts this
energy last by choice. EOF ends the data, not the four-zero record.
Only symmetry-forbidden
records are omitted. Allowed zeros are retained. Precision suffices to read
back the working type.

### Derivation

See [CI-EQ-108](../derivations/ci/ci.md#ci-eq-108) for unique ordering,
[CI-EQ-002](../formulation/ci/ci.md#ci-eq-002) for inactive folding,
[DET-EQ-005](../formulation/ci/ci.md#det-eq-005) for exclusions,
[CI-EQ-007](../formulation/ci/ci.md#ci-eq-007) for records and the
[converter design](../design/ci.md#integral-file-converter).

### Basis

[Knowles and Handy (1989)](../references/bibliography.md#knowles-1989),
pp. 80–81, DOI `10.1016/0010-4655(89)90033-7`. See the
[verification record](../verification/ci.md).

## Output and errors

Standard output is [version-3 JSON](outputs.md), not the integral text.
`input` echoes the request, `thresholds` is empty. `results.fcidump` contains
`file`, `sha256` of the text, integer `two_body_records`, `one_body_records`,
`core_records` (one), `ms2`, `isym` and `labels` (entries `code` starting at
one and `label`). No additional side-cars or converter warnings. The converter does not
call BLAS: `provenance.libraries.blas_lapack` is `none` and
`provenance.threads.linear_algebra` is null for binary32 and binary64
(1 for the serial extended types). The converter
loads both arrays; the CI solve's memory budget does not apply.

Publication requires hard links in the target directory (clarified in implementation (M7 part F)).
The converter links the complete temporary file without replacement, then
removes its temporary name. Even a dangling symlink or a competing file
created during conversion causes `invalid_input` at `file`. If publication
fails, a temporary file may remain only if cleanup persistently fails. The
diagnostic then names the temporary file and reports the cleanup error.
A cleanup or stdout failure can leave the complete target. If stdout cannot be flushed,
the converter reports this on stderr and exits 1. `ORBSYM=` is empty only
for zero active orbitals; then only the core record follows the header.

Exit 0 on success or 1 with no results on failure. Unexpected keys, bad
paths or types, existing target, ambiguous or absent species, incompatible
source, array shape, precision or digest are `invalid_input` at the relevant
key or source field. Unavailable types are `unsupported`; unreadable files
or write failures are `io_failure`. Checksums detect file changes, not edits
to the JSON itself. Use an unmodified archive and a separate target per run.
