# Outputs

Verified at M11

With working standard output every executable writes one JSON document, the `mahoqc-output` document,
version 3, to standard output, and large arrays to side-car files. The one line of
[`--version`](input-document.md#version) is the only output that is not JSON. This page
describes the parts that all executables share. The members of `results` are
described on the page of each executable. The normative definitions are
[`docs/design/input-output-schema.md`](../design/input-output-schema.md) (output
document, provenance, errors), [`docs/design/side-car-format.md`](../design/side-car-format.md)
(side-car files), [`docs/design/scalar-types.md`](../design/scalar-types.md#output)
(number forms) and [`docs/design/units-and-constants.md`](../design/units-and-constants.md#unit-names)
(unit names).

<a id="the-output-document"></a>
## The output document

Members, in this fixed order:

| Member | Content |
| --- | --- |
| `schema` | `{"name": "mahoqc-output", "version": 3}` |
| `status` | `success` or `error` |
| `provenance` | What determines the numbers ([below](#provenance)) |
| `input` | On success, the executable fills defaults for options it owns, expands XYZ into inline geometry and archives restart data. Pass-through objects are not defaulted. Keep the side-cars for replay |
| `thresholds` | Every threshold in effect, with its value in the working scalar type (`{}` when the executable has none) |
| `results` | The results; on success only. Defined by each executable |
| `error` | In place of `results` when `status` is `error` ([below](#error-documents)) |
| `warnings` | Conditions that did not stop the calculation, an array of English messages |
| `run` | Values that differ between identical runs ([below](#run-record)) |

For successful runs, expect byte identity apart from `run` only with the
same input, data, executable, shared libraries, processor model, scalar type
and numerical context, with **one** backend thread
([runtime model](../design/runtime-model.md#reproducibility)). Error messages
can include varying temporary names. A failed stdout write can leave no
usable document (exit 1 and a diagnostic on stderr for a write error).

[`mahoqc-ci`](mahoqc-ci.md#output) keeps the HF total and adds `results.ci`
(including `roots` with spin and symmetry information), `ci_` thresholds
and, on request, two unpacked hartree side-cars under `results.ci_integrals`.
With `ci.density` it adds `results.ci.density`, `rdm_` thresholds and [density files](mahoqc-ci.md#density-files).

[`mahoqc-mp2`](mahoqc-mp2.md#output) keeps `results.energy.total` at HF and
adds `results.mp2.total` (hartree) and `mp2_` thresholds. Only the HF
matrices and any archived guess copies are side-cars. Replay `input`, not
the MP2 output as a restart file.

[`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md#output) adds to that `geometry`, `gradient` with
its terms and `results.mp2_gradient`, further `mp2_` thresholds and, on request, [density files](mahoqc-mp2-gradient.md#files).

With `method.correlation` `"mp2"` [`mahoqc-optimize`](mahoqc-optimize.md#output) adds `mp2` to every row, two energies to `final_energy`,
`final_mp2` and `final_mp2_gradient`; [`mahoqc-frequencies`](mahoqc-frequencies.md#output) adds `mp2_total` and `mp2_corrected` to `results.reference.energy`, the objects `results.reference.mp2` and `results.reference.mp2_gradient`, and `mp2` to `results.displacements`. No file is added.
`results.final_energy.total` and `results.reference.energy.total` stay at HF: read `mp2_total` there.
With `"ccsd"` or `"ccsd(t)"` the same members have `cc` in the place of `mp2`: `final_cc`, `final_cc_gradient`, `results.reference.cc`, `results.reference.cc_gradient`, `cc_total`, `cc_corrected`.

[`mahoqc-cc`](mahoqc-cc.md#output) keeps `results.energy.total` at HF and adds
`results.cc` with `ccsd.total` and, for CCSD(T), `triples.total` (hartree), and `cc_`
thresholds. It writes no file with amplitudes; the side-cars are those of HF.
[`mahoqc-cc-gradient`](mahoqc-cc-gradient.md#output) adds to that `geometry`, `gradient` with its terms and `results.cc_gradient`,
further `cc_` thresholds and, on request, [density files](mahoqc-cc-gradient.md#files).

[`mahoqc-gausslet-scf`](mahoqc-gausslet-scf.md#output) has members of its own: `results.energy.total` in hartree, occupied orbitals only, `error_estimates` with the names of the errors that
no number shows, and `results.hamiltonian`, whose [format](mahoqc-gausslet-scf.md#export-of-the-hamiltonian) has a version of its own.

[`mahoqc-gausslet-mp2`](mahoqc-gausslet-mp2.md#output) has members of its own too: `results.energy.correlation` and `total` in hartree, with `kind` `one_step` **a random number** with the estimated standard deviation `results.step.standard_deviation`; `results.not_estimated`; and with `gausslet_mp2.active` `results.active_space` with files.

[`mahoqc-gausslet-cc`](mahoqc-gausslet-cc.md#output): `results.energy.correlation` and `total` are those of CCSD in hartree, with `kind` `whole_basis` **a random number** with the estimated `results.standard_deviation`; `results.triples.total` contains the triples of the active space; `results.not_estimated`. It writes no side-car file.

In the SCF family `input.numerics.thresholds.symmetry_distance` records an
optional override only. Top-level `thresholds.symmetry_distance` and
`symmetry_arithmetic` are effective distances in bohr, both null for a
single atom or when detection is unavailable.

<a id="numbers-and-quantities"></a>
### Numbers and quantities

A physical quantity is an object with its unit, for example
`{"value": -7.49633191228515e+01, "unit": "hartree"}`. An array quantity has
`unit`, `shape` and `values`, the elements in a flat list with the **first
index varying fastest** (column-major). A complex array also has
`"complex": true` and each element is a `[real, imaginary]` pair. Counts,
labels and options are plain JSON values.

| Scalar type | Real numbers are written as |
| --- | --- |
| `binary32`, `binary64` | JSON numbers in scientific form with the fewest digits that read back to the same value, for example `7.142857142857143e-01` |
| `binary128` | JSON strings with 36 significant digits |
| `mpfr` | JSON strings with $\lceil p \log_{10} 2 \rceil + 1$ significant digits (79 at 256 bits) |

These exponent forms describe computed scientific reals, not timing,
metadata or input echoes. Supplied real tokens can remain numbers or
strings with their original decimal spelling (`2`, `"2"`, `"0.00100"`).

<a id="units"></a>
### Units

| Unit name | Meaning |
| --- | --- |
| `hartree` | Hartree energy (atomic unit); all energies and energy-like matrices, and the net torque of `mahoqc-scf-gradient` |
| `bohr` | Bohr radius (atomic unit); computed lengths |
| `hartree_per_bohr` | Hartree per bohr (atomic unit of force); nuclear gradients of [`mahoqc-scf-gradient`](mahoqc-scf-gradient.md#output), [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md#output), [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md#output) and [`mahoqc-frequencies`](mahoqc-frequencies.md#output), gradients and forces of [`mahoqc-optimize`](mahoqc-optimize.md#output) |
| `hartree_per_bohr_squared` | Hartree per bohr squared; Cartesian Hessian, asymmetry and symmetry defect of [`mahoqc-frequencies`](mahoqc-frequencies.md#output), and the `optimization.initial_hessian_scale` of [`mahoqc-optimize`](mahoqc-optimize.md#input) |
| `hartree_per_bohr_squared_per_electron_mass` | Mass-weighted external residuals |
| `electron_mass`, `unified_atomic_mass_unit` | Assigned mass and its input or tabulated value |
| `reciprocal_centimeter` | Signed harmonic wavenumbers, additional to energies in hartree |
| `square_root_bohr`, `reciprocal_bohr`, `reciprocal_bohr_squared`, `bohr_squared` | Weights and terms of the [gausslet Hamiltonian](mahoqc-gausslet-scf.md#export-of-the-hamiltonian) |
| `mixed` | Its error records: two rows have the unit of the matrix, the others none; `fields` names the rows |
| `angstrom` | $10^{-10}$ m; input lengths only (geometries, the trust radii of `mahoqc-optimize`) |
| `dimensionless` | No unit, for array quantities such as overlaps, coefficients and densities |
| `second` | SI second; only the timings of `run` |

Computed results use atomic units except where indicated, notably the
additional mass in u and wavenumbers in reciprocal centimeters. Echoes
can retain angstrom. The constants set is CODATA 2022, named
`CODATA2022` in `provenance.constants_set` ([`codata-2022`](../references/bibliography.md#codata-2022)).

<a id="provenance"></a>
## Provenance

| Member | Content |
| --- | --- |
| `program` | Executable name, for example `mahoqc-scf` |
| `version` | [Version text](../design/input-output-schema.md#version-text) `YYYYMMDD-mNNN`: the UTC date of the Git commit of the build (committer date, not the build date) and the milestone, followed by `-dev` until that milestone is closed, for example `20261225-m009-dev`. The date is `unknown` when it cannot be determined, as in a source archive (`unknown-m009-dev`). Builds of source revisions that predate this form write `0.0.0` |
| `source_revision` | Git commit of the build (`unknown` for a source archive); `-modified` is appended for a working tree with uncommitted changes |
| `compiler` | Compiler and version |
| `libraries` | `c_library`, `blas_lapack` (library and configuration), plus `mplapack` with either extended type (`"<version> (revision <revision>)"`, revision from `MAHOQC_MPLAPACK_REVISION`); `gmp`, `mpfr`, `mpc`, `gmpfrxx_mkii` only in MPFR builds |
| `processor` | Model name of the first processor in `/proc/cpuinfo` |
| `scalar_type` | `name`, `precision_bits`, `rounding` (`nearest_even`), and for `mpfr` also `exponent_minimum` and `exponent_maximum`; `null` when the failure precedes the choice of type |
| `constants_set` | `CODATA2022` |
| `data_files` | The external data files read and verified, in the order read: for a basis set `kind` (`basis_set`), `name`, `file`, `sha256`, `bse_name`, `bse_version`; for isotope masses `kind` (`isotope_masses`), `name`, `file`, `sha256`; for the line of [`mahoqc-gausslet-scf`](mahoqc-gausslet-scf.md) the same with the kind `gausslet_line`, whose bytes are part of the program; for [`mahoqc-gausslet-mp2`](mahoqc-gausslet-mp2.md#output) the same for the document of its reference (`gausslet_reference`) and each file of it (`gausslet_reference_file`), and for [`mahoqc-gausslet-cc`](mahoqc-gausslet-cc.md#output) before these the document of the active space (`gausslet_space`) and its files (`gausslet_space_file`). A later error keeps the entries. `[]` when none was accepted |
| `threads` | `linear_algebra`: the thread count of the back end of the scalar type (that of BLAS and LAPACK for `binary32` and `binary64`, 1 for MPLAPACK); null when unknown or when the converter has no binary32/64 backend |

A string that cannot be determined is `"unknown"`; a number that cannot be
determined is `null`.

<a id="run-record"></a>
## Run record

| Member | Content |
| --- | --- |
| `started` | Start time in UTC, `YYYY-MM-DDThh:mm:ssZ` |
| `wall_time` | Quantity in `second` |
| `data_directory` | `{"path": ..., "source": "environment"}` or `{"path": ..., "source": "executable"}` for the basis-set data directory read, or `null` when none was needed |

Comparison tools ignore `run`.

<a id="error-documents"></a>
## Error documents

A reported failure on usable stdout produces a valid output document, with `status` set to
`error`, an `error` record in place of `results`, and exit status 1:

```json
{ "error": { "kind": "invalid_input", "message": "...", "location": "system.charge" } }
```

| Kind | Meaning |
| --- | --- |
| `invalid_input` | The input document or a file it refers to violates the schema, or the request is inconsistent |
| `unsupported` | The request is valid but this build cannot serve it (a scalar type not built, $\ell > 6$, effective core potentials, Slater functions) |
| `not_converged` | An iteration reached its limit (SCF, Davidson, CCSD or MP2 response iteration cap, or optimization evaluation cap), or the solver of `mahoqc-gausslet-scf` made no more progress |
| `numerical_failure` | An arithmetic check failed (some input range guards instead give `invalid_input`), a matrix that must be positive definite is not, or an eigensolver failed |
| `io_failure` | A file could not be read or written |
| `internal_error` | A defect in MahoQC, including "out of memory" |

`location` is a path of keys joined by dots with array indices from zero in
brackets (`system.geometry.atoms[1].position[2]`); `(document)` for the whole
document; `line L, column C` for a JSON syntax error; `null` when no input item
is responsible. An error inside an XYZ file is located at
`system.geometry.file` with file, line and column for lexical or coordinate errors; coincident atoms can be identified by a pair of lines instead.

If the output cannot be written and the system reports this to the program, the exit
status is 1, with a message on standard error. If the reader of a pipe has gone, the
system may end the program by a signal, without a message.

Early errors can leave `input`, `thresholds`, `provenance.scalar_type` and
`provenance.threads.linear_algebra` null. Later errors can retain partial
provenance, echoes and thresholds (for instance, no default guess or derived
gates after SCF nonconvergence). Warnings already attached survive, but a
failure need not contain every warning. There are never partial `results`.

The SCF family activates `Detected group: <group>; ` after molecule validation,
before interpreting `method`; standalone `mahoqc-symmetry` does
so after subgroup form and distance checks. The name is `undetermined`
until detection succeeds.

<a id="side-car-files"></a>
## Side-car files

`output.inline_limit` controls arrays that allow either storage form, such
as integral arrays and the symmetry-adapted coefficients. It does not
move every array to a file when set to zero. Nuclear gradients, their
terms and frequency spectra stay inline.

SCF coefficient and density matrices are always side-cars, including the
energy-weighted density (`density_energy_weighted`, `hartree`) of
[`mahoqc-scf-gradient`](mahoqc-scf-gradient.md#output). So are the
`trajectory` (`bohr`) of [`mahoqc-optimize`](mahoqc-optimize.md#output)
and `hessian` and `normal_modes` of
[`mahoqc-frequencies`](mahoqc-frequencies.md#output), and the
[files](mahoqc-gausslet-scf.md#files) of `mahoqc-gausslet-scf` and of [`mahoqc-gausslet-mp2`](mahoqc-gausslet-mp2.md#files).
A side-car array is replaced in the JSON by its description:

```json
{
  "unit": "hartree",
  "shape": [7, 7, 7, 7],
  "file": "water-sto3g.spherical_electron_repulsion.bin",
  "element_type": "binary64",
  "complex": false,
  "byte_order": "little",
  "symmetry": "none",
  "sha256": "..."
}
```

| Field | Meaning |
| --- | --- |
| `unit`, `shape` | As for an inline array |
| `file` | File name, a plain file name in `output.directory` (as echoed in `input.output.directory`, relative to the input directory) |
| `element_type` | The scalar type of the elements; that of the run, but for the error records of a gausslet Hamiltonian, which are `binary64` in `binary32` |
| `precision_bits` | Only for `mpfr` |
| `complex` | Whether each element is a real/imaginary pair |
| `byte_order` | Only for binary files: always `little` |
| `symmetry` | `none`: every element is stored. `rdm_spin_blocks`: the [packed density matrices](mahoqc-ci.md#density-files) of `mahoqc-ci`, [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md#reading-the-files) and [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md#files) |
| `packing` | Only for `rdm_spin_blocks`: `order` and `orbitals` |
| `sha256` | SHA-256 of the bytes of the file ([FIPS 180-4](../references/bibliography.md#fips-180-4)) |

The file holds the elements and nothing else, first index fastest: element
$(i, j, k, l)$ of an array of shape $(n_1, n_2, n_3, n_4)$ is element
$i + n_1 (j + n_2 (k + n_3 l))$ of the file, counting from zero.

| Scalar type | File |
| --- | --- |
| `binary32`, `binary64`, `binary128` | `<prefix>.<quantity>.bin`: IEEE 754 interchange encodings of 4, 8 or 16 bytes, least significant byte first, no header |
| `mpfr` | `<prefix>.<quantity>.txt`: one decimal number per line in the `mpfr` output form, without quotes; a complex element is two numbers separated by a space |

A `binary32` or `binary64` file can be read by general tools from its
description. This Python 3 example requires NumPy; run it in the directory
containing the binary64 water integral files:

```python
import numpy as np
eri = np.fromfile("water-sto3g.spherical_electron_repulsion.bin", dtype="<f8").reshape((7, 7, 7, 7), order="F")
```

On x86-64 the NumPy type `float128` is the 80-bit extended format, not
binary128; a `binary128` file needs a reader for the IEEE encoding.

A side-car is written under a temporary name and renamed when complete, so an
interrupted run leaves no truncated file under the final name. This protects
**one file**, not a set.

<a id="publication-order"></a>
**Order of the files, and what an error leaves.** No final name is touched before
the calculation is complete. Validation and calculation failures therefore leave no new file,
restart archives included, and keep older files of the same names. Then the files appear in this order:

| Program | Files, in the order in which they get their final names |
| --- | --- |
| `mahoqc-scf`, `mahoqc-mp2`, `mahoqc-cc` | The *SCF files*: with a restart the copies of the guess (`guess_coefficients_...`), then `coefficients_...`, `density_total`, and for UHF and ROHF `density_alpha`, `density_beta`; alpha before beta throughout |
| `mahoqc-scf-gradient` | SCF files, `density_energy_weighted` |
| `mahoqc-optimize` | SCF files (coefficients and densities of the final geometry), `trajectory` |
| `mahoqc-frequencies` | Copies of the guess, `hessian`, `normal_modes`; no SCF matrices |
| `mahoqc-mp2-gradient`, `mahoqc-cc-gradient` | Requested density files ([MP2](mahoqc-mp2-gradient.md#files), [coupled cluster](mahoqc-cc-gradient.md#files)), order one before order two; SCF files |
| `mahoqc-ci` | Requested [density files](mahoqc-ci.md#density-files), root by root in increasing order of the matrix, packed before spin-summed, then pair by pair; with `ci.write_integrals` `ci_one_body`, `ci_two_body`; SCF files |
| `mahoqc-integrals` | Arrays above the inline limit: `cartesian_...`, then `spherical_...`, each `overlap`, `kinetic_energy`, `nuclear_attraction`, `electron_repulsion` |
| `mahoqc-symmetry` | `adapted_coefficients`, if above the inline limit |
| `mahoqc-gausslet-scf` | The [files](mahoqc-gausslet-scf.md#files) of the export, if requested, then the orbitals |
| `mahoqc-gausslet-mp2` | With `active` `gausslet_active_orbitals`, `gausslet_active_rotation`, and with `integrals` `gausslet_active_one_body`, `gausslet_active_two_body` |

**Once one file has its final name, a later error leaves it there**, new or in place of an older
file, although the run ends with exit status 1 and without `results`. This holds for every program and
also if no optional file was requested: the set can be incomplete and mixed with files of an earlier run.
The density files of `mahoqc-ci`, `mahoqc-mp2-gradient` and `mahoqc-cc-gradient`, and all files of `mahoqc-gausslet-scf` and `mahoqc-gausslet-mp2`, are complete before the first of them is
renamed; every other file is written and renamed before the next one is begun. If only the JSON output cannot be
written, all files are there. `mahoqc-system` and `mahoqc-gausslet-cc` write no file, and `mahoqc-fcidump` has [its own rules](mahoqc-fcidump.md).

A missing stdin prefix can fail at the first side-car (`invalid_input`, `output.prefix`).
Directory writability is checked late even for inline runs; only `mahoqc-gausslet-scf` and `mahoqc-gausslet-mp2` check both before the calculation, and `mahoqc-gausslet-cc` the directory. A failure to create, write or rename a file is an
`io_failure` at `output.directory`. Typical messages are `Cannot create <temporary>: ...`,
`Cannot write <temporary>: ...` or `Cannot rename <temporary> to <final>: ...`,
where the temporary name ends in `.partial-<hex>`. Use a fresh directory or prefix. Discard
files from a failed run; if names were reused, check hashes against prior
JSON and restore from backup or rerun before using those results. Keep the JSON
output together with its side-cars: the descriptions refer to them by name and
checksum. Which arrays may leave the JSON is fixed: individual geometries, per-atom
quantities, scalars and iteration histories stay inline; the optimization
trajectory is a separate array of geometries in a side-car
([`side-car-format.md`](../design/side-car-format.md)).

<a id="converters"></a>
## Converters

[`mahoqc-fcidump`](mahoqc-fcidump.md) writes a text file from a saved CI
run with integral side-cars. Its JSON echoes the conversion request, not a
calculation input, and gives the digest, counts and label map in
`results.fcidump`. QCSchema conversion is not available.
