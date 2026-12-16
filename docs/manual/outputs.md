# Outputs

Verified at M5 part E (2026-12-16, `de5cb5b`): water side-cars and M5
storage rules. Earlier checks at M5 part A (commit `bb48440`, 2026-12-14): the commands, examples
and quoted messages of this page were run with a Release build of that commit
(all four scalar types); conditions that this build cannot produce (a scalar
type not built, a serial BLAS, exhausted memory) are stated from the design
documents. Updated at M5 part B (working tree of part B on commit `4e5bdf0`,
2026-12-14): the unit `hartree_per_bohr`, the side-car quantity
`density_energy_weighted` and the error prefix of `mahoqc-scf-gradient`, run
with the executables of that tree. Updated at M5 part C (working tree of part
C on commit `0b78ec5`, 2026-12-14): the units and side-car of
`mahoqc-optimize`, run with the executables of that tree.

Every executable writes one JSON document, the `mahoqc-output` document,
version 3, to standard output, and large arrays to side-car files. This page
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
| `input` | The complete input after defaults are filled in and referenced files are read: an XYZ file is echoed as an inline geometry, every input number with its decimal text as given. The output and its side-cars suffice to repeat the calculation |
| `thresholds` | Every threshold in effect, with its value in the working scalar type (`{}` when the executable has none) |
| `results` | The results; on success only. Defined by each executable |
| `error` | In place of `results` when `status` is `error` ([below](#error-documents)) |
| `warnings` | Conditions that did not stop the calculation, an array of English messages |
| `run` | Values that differ between identical runs ([below](#run-record)) |

Apart from `run`, two runs with the same input, data files, executable,
libraries, processor and thread count write the same bytes
([`runtime-model.md`](../design/runtime-model.md#reproducibility)).

<a id="numbers-and-quantities"></a>
### Numbers and quantities

A physical quantity is an object with its unit, for example
`{"value": -7.496331912285146e+01, "unit": "hartree"}`. An array quantity has
`unit`, `shape` and `values`, the elements in a flat list with the **first
index varying fastest** (column-major). A complex array also has
`"complex": true` and each element is a `[real, imaginary]` pair. Counts,
labels and options are plain JSON values.

| Scalar type | Real numbers are written as |
| --- | --- |
| `binary32`, `binary64` | JSON numbers in scientific form with the fewest digits that read back to the same value, for example `7.142857142857143e-01` |
| `binary128` | JSON strings with 36 significant digits |
| `mpfr` | JSON strings with $\lceil p \log_{10} 2 \rceil + 1$ significant digits (79 at 256 bits) |

A real is always written with an exponent, so it is never mistaken for an
integer. Reading a string back at the same precision gives the same value.

<a id="units"></a>
### Units

| Unit name | Meaning |
| --- | --- |
| `hartree` | Hartree energy (atomic unit); all energies and energy-like matrices, and the net torque of `mahoqc-scf-gradient` |
| `bohr` | Bohr radius (atomic unit); all output lengths |
| `hartree_per_bohr` | Hartree per bohr (atomic unit of force); nuclear gradients of [`mahoqc-scf-gradient`](mahoqc-scf-gradient.md#output) (M5 part B) and forces of [`mahoqc-optimize`](mahoqc-optimize.md#output) (M5 part C) |
| `hartree_per_bohr_squared` | Hartree per bohr squared; Cartesian Hessian, asymmetry and symmetry defect of [`mahoqc-frequencies`](mahoqc-frequencies.md#output), and the `optimization.initial_hessian_scale` of [`mahoqc-optimize`](mahoqc-optimize.md#input) |
| `hartree_per_bohr_squared_per_electron_mass` | Mass-weighted external residuals |
| `electron_mass`, `unified_atomic_mass_unit` | Assigned mass and its input or tabulated value |
| `reciprocal_centimeter` | Signed harmonic wavenumbers, additional to energies in hartree |
| `angstrom` | $10^{-10}$ m; input lengths only (geometries, the trust radii of `mahoqc-optimize`) |
| `dimensionless` | No unit, for array quantities such as overlaps, coefficients and densities |
| `second` | SI second; only the timings of `run` |

Outputs are in atomic units. The constants set is CODATA 2022, named
`CODATA2022` in `provenance.constants_set` ([`codata-2022`](../references/bibliography.md#codata-2022)).

<a id="provenance"></a>
## Provenance

| Member | Content |
| --- | --- |
| `program` | Executable name, for example `mahoqc-scf` |
| `version` | MahoQC version |
| `source_revision` | Git commit of the build; `-modified` is appended for a working tree with uncommitted changes |
| `compiler` | Compiler and version |
| `libraries` | `c_library`, `blas_lapack` (library and configuration), and in builds with `binary128` or `mpfr` also `gmp`, `mpfr`, `mpc`, `gmpfrxx_mkii` and `mplapack` (`"<version> (revision <revision>)"`, the revision from `MAHOQC_MPLAPACK_REVISION`) |
| `processor` | Model name of the first processor in `/proc/cpuinfo` |
| `scalar_type` | `name`, `precision_bits`, `rounding` (`nearest_even`), and for `mpfr` also `exponent_minimum` and `exponent_maximum`; `null` when the failure precedes the choice of type |
| `constants_set` | `CODATA2022` |
| `data_files` | The external data files read and verified, in the order read: for a basis set `kind` (`basis_set`), `name`, `file`, `sha256`, `bse_name`, `bse_version`; for isotope masses `kind` (`isotope_masses`), `name`, `file`, `sha256`. `[]` when none was read |
| `threads` | `linear_algebra`: the thread count of the back end of the scalar type (that of BLAS and LAPACK for `binary32` and `binary64`, 1 for MPLAPACK) |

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

A failure still produces a valid output document, with `status` set to
`error`, an `error` record in place of `results`, and exit status 1:

```json
{ "error": { "kind": "invalid_input", "message": "...", "location": "system.charge" } }
```

| Kind | Meaning |
| --- | --- |
| `invalid_input` | The input document or a file it refers to violates the schema, or the request is inconsistent |
| `unsupported` | The request is valid but this build cannot serve it (a scalar type not built, $\ell > 6$, effective core potentials, Slater functions) |
| `not_converged` | An iteration reached its limit (SCF iteration cap) |
| `numerical_failure` | A value left the range of the scalar type, a NaN or infinity arose, a matrix that must be positive definite is not, or an eigensolver failed |
| `io_failure` | A file could not be read or written |
| `internal_error` | A defect in MahoQC, including "out of memory" |

`location` is a path of keys joined by dots with array indices from zero in
brackets (`system.geometry.atoms[1].position[2]`); `(document)` for the whole
document; `line L, column C` for a JSON syntax error; `null` when no input item
is responsible. An error inside an XYZ file is located at
`system.geometry.file` and its message names the file, line and column.

Fields that cannot be filled because the failure came early are `null`: before
the input is read, `input`, `thresholds`, `provenance.scalar_type` and
`provenance.threads.linear_algebra` are `null`. An error document has no
partial results, and no success side-car is promised.

`mahoqc-scf`, `mahoqc-scf-gradient`, `mahoqc-optimize`, `mahoqc-frequencies` and `mahoqc-symmetry` prefix the message of every error that occurs
after the molecule has been validated with `Detected group: <group>; `, where
`<group>` is the detected point group, or `undetermined` before detection has
succeeded.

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
[`mahoqc-frequencies`](mahoqc-frequencies.md#output).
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
| `element_type` | The scalar type of the elements |
| `precision_bits` | Only for `mpfr` |
| `complex` | Whether each element is a real/imaginary pair |
| `byte_order` | Only for binary files: always `little` |
| `symmetry` | `none`: every element is stored (no packing is defined yet) |
| `sha256` | SHA-256 of the bytes of the file ([FIPS 180-4](../references/bibliography.md#fips-180-4)) |

The file holds the elements and nothing else, first index fastest: element
$(i, j, k, l)$ of an array of shape $(n_1, n_2, n_3, n_4)$ is element
$i + n_1 (j + n_2 (k + n_3 l))$ of the file, counting from zero.

| Scalar type | File |
| --- | --- |
| `binary32`, `binary64`, `binary128` | `<prefix>.<quantity>.bin`: IEEE 754 interchange encodings of 4, 8 or 16 bytes, least significant byte first, no header |
| `mpfr` | `<prefix>.<quantity>.txt`: one decimal number per line in the `mpfr` output form, without quotes; a complex element is two numbers separated by a space |

A `binary32` or `binary64` file can be read by general tools from its
description, for example with NumPy:

```python
import numpy as np
eri = np.fromfile("water-sto3g.spherical_electron_repulsion.bin", dtype="<f8").reshape((7, 7, 7, 7), order="F")
```

On x86-64 the NumPy type `float128` is the 80-bit extended format, not
binary128; a `binary128` file needs a reader for the IEEE encoding.

A side-car is written under a temporary name and renamed when complete, so an
interrupted run leaves no truncated file under the final name. This protects
**one file**, not a set. Validation and calculation failures publish no new
success files, including restart archives. A late `io_failure` at
`output.directory` can leave some complete files, even replacements of
older files, without success JSON. Use a fresh directory or prefix. Discard
files from a failed run; if names were reused, check hashes against prior
JSON and restore from backup or rerun before using those results. Keep the JSON
output together with its side-cars: the descriptions refer to them by name and
checksum. Which arrays may leave the JSON is fixed: geometries, per-atom
quantities, scalars and iteration histories are always inline
([`side-car-format.md`](../design/side-car-format.md)).

<a id="converters"></a>
## Converters

QCSchema and FCIDUMP ([Knowles and Handy 1989](../references/bibliography.md#knowles-1989))
are planned as converters outside the executables; none exists at this
revision.
