# The input document

Verified at M11

Each calculation reads one `mahoqc-input` JSON document, version 2.
The [FCIDUMP converter](mahoqc-fcidump.md#input) instead reads a request
naming a saved CI result. This page describes the parts calculations share:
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
mahoqc-<module> --version
```

`-` reads the input from standard input. The output document goes to standard
output, diagnostics to standard error, and the exit status is 0 when the
output `status` is `success` and 1 otherwise. A wrong number of arguments is
also reported by an error document (kind `invalid_input`, no location, a usage
message) with exit status 1, so a usable stdout carries one JSON
document ([`runtime-model.md`](../design/runtime-model.md#executables)).

The *input directory* is the directory of the input file, or the current
directory for standard input. Relative paths in the input (`system.geometry.file`,
`output.directory`, `method.guess.file` in the SCF family, `gausslet_mp2.reference`, `gausslet_cc.space`) are resolved against
it. XYZ files, restart files and the output documents that the gausslet programs read also accept absolute paths; the output directory
does not.

<a id="version"></a>
**`--version`**, given alone, prints one line and exits with status 0. It reads no input.
It is the only output that is not JSON:

```text
mahoqc-cc 20261224-m009-dev (0123abc-modified)
```

These are the program, the [version text](outputs.md#provenance) of
`provenance.version`, and in parentheses the first seven digits of the Git commit, with
`-modified` if the source had uncommitted changes. A program built without Git prints
`unknown` for the date and the commit: `mahoqc-cc unknown-m009-dev (unknown)`. With any
other argument beside it the usage error above is reported. A file of this name can be
read as `./--version`. For a line that cannot be written see [failed output](outputs.md#error-documents).

<a id="json-rules"></a>
## JSON rules

- UTF-8 JSON (RFC 8259). Keys are lower-case ASCII letters, digits and single
  underscores, beginning with a letter and not ending in an underscore. A key occurs at most once in an object.
- `schema` must be the **first** member of the document.
- Unknown keys are errors where options are consumed. Inside pass-through
  objects JSON and key syntax still apply, but option names are not checked.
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
| `method` | object | per executable | Method and its options; see each executable. `method.correlation` belongs to [`mahoqc-optimize`](mahoqc-optimize.md#input) and [`mahoqc-frequencies`](mahoqc-frequencies.md#input) only |
| `basis` | object | per executable | Basis set; see [`mahoqc-integrals`](mahoqc-integrals.md#the-basis-section) |
| `symmetry` | object | no | Point-group options; see [Symmetry](symmetry.md) |
| `frequencies` | object | no | Per-atom mass overrides; accepted only by [`mahoqc-frequencies`](mahoqc-frequencies.md#input), as is `numerics.thresholds.finite_difference_step` |
| `ci` | object | only for CI | Required `method` and [CI controls](mahoqc-ci.md#input); rejected by other calculations |
| `mp2` | object | no | `frozen_core` (default 0) and `memory_mib` (default 512); accepted by [`mahoqc-mp2`](mahoqc-mp2.md#input) and [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md#input), and with `method.correlation` `"mp2"` by [`mahoqc-optimize`](mahoqc-optimize.md#input) and [`mahoqc-frequencies`](mahoqc-frequencies.md#input) |
| `mp2_gradient` | object | no | `max_iterations` (default 200) and `density`; accepted by [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md#input), as is `numerics.thresholds.mp2_response`, and with `method.correlation` `"mp2"`, without `density`, by `mahoqc-optimize` and `mahoqc-frequencies` |
| `cc` | object | no | `model`, `formulation`, `frozen_core`, `max_iterations`, `diis_size` and `memory_mib`, all with defaults; accepted by [`mahoqc-cc`](mahoqc-cc.md#input) and [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md#input), as are `numerics.thresholds.cc_residual` and `cc_energy_change`, and with `method.correlation` `"ccsd"` or `"ccsd(t)"`, without `model`, by [`mahoqc-optimize`](mahoqc-optimize.md#input) and [`mahoqc-frequencies`](mahoqc-frequencies.md#input) |
| `cc_gradient` | object | no | `max_iterations` (default 200) and `density`; accepted by [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md#input), as are `numerics.thresholds.cc_multipliers` and `cc_response`, and with the same values of `method.correlation`, without `density`, by `mahoqc-optimize` and `mahoqc-frequencies` |
| `gausslet` | object | only for `mahoqc-gausslet-scf` | Basis, integrals, start and export of [`mahoqc-gausslet-scf`](mahoqc-gausslet-scf.md#input), which alone accepts it, as it does `numerics.thresholds.gausslet_residual`. Its lengths are in bohr |
| `gausslet_mp2` | object | only for `mahoqc-gausslet-mp2` | Reference, functions, step and active space of [`mahoqc-gausslet-mp2`](mahoqc-gausslet-mp2.md#input), which alone accepts it |
| `gausslet_cc` | object | only for `mahoqc-gausslet-cc` | Active space, model, random vectors and solver of [`mahoqc-gausslet-cc`](mahoqc-gausslet-cc.md#input), which alone accepts it |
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
| [`mahoqc-ci`](mahoqc-ci.md) | **required**, RHF or ROHF | **required** | read (enabled by default), CI blocks by the largest commuting sign subgroup of the final group |
| [`mahoqc-mp2`](mahoqc-mp2.md) | **required**, RHF, UHF or ROHF | **required** | read (enabled by default), same final group for SCF and MP2 |
| [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md) | **required**, RHF, UHF or ROHF | **required** | read (enabled by default), as for `mahoqc-mp2` |
| [`mahoqc-cc`](mahoqc-cc.md) | **required**, RHF, UHF or ROHF | **required** | read (enabled by default); the final group checks the amplitudes |
| [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md) | **required**, RHF, UHF or ROHF | **required** | read (enabled by default), as for `mahoqc-cc`; the group also checks the multipliers and the gradient |
| [`mahoqc-gausslet-scf`](mahoqc-gausslet-scf.md) | **required**, RHF | **refused** | **refused** |
| [`mahoqc-gausslet-mp2`](mahoqc-gausslet-mp2.md) | **refused** | **refused** | **refused** |
| [`mahoqc-gausslet-cc`](mahoqc-gausslet-cc.md) | **refused** | **refused** | **refused** |
| [`mahoqc-optimize`](mahoqc-optimize.md) | **required** | **required** | read (enabled by default), as for `mahoqc-scf`; the working group is kept for the whole optimization |

"Passed through" means that the section must be an object, is not
interpreted, and is echoed in the output as given. You can therefore run the
input of an SCF calculation through `mahoqc-system` to obtain the nuclear
repulsion energy and the electron counts if its thresholds are empty or absent.
Sections that only one program accepts are not passed through: from an input of `mahoqc-gausslet-scf`
first remove `gausslet`, as well as its threshold.

After JSON parsing, the common reader checks allowed top-level names before
schema contents, then numerical settings (including threshold names), output
syntax, required `system` object and kinds of optional sections present,
before geometry. Checking an object is not interpreting its contents or
requiring it to be present. Drivers add checks: in particular integrals
prechecks nonempty threshold objects. See each page for later ordering.

<a id="system"></a>
## `system`

| Key | Type | Default | Allowed values |
| --- | --- | --- | --- |
| `system.geometry` | object | required | One of the two forms below |
| `system.charge` | integer | required | Must leave a nonnegative signed 64-bit electron count; overflow even from a negative charge gives `invalid_input` at `system.charge` |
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
| `system.geometry.file` | string | required | Absolute XYZ path or relative to the input directory |

An XYZ file has the number of atoms on the first line (a decimal integer of at
least 1, without sign or leading zeros). The second line is mandatory but
its comment may be empty. Each atom then takes one nonblank line: an element
symbol and three coordinates **in angstrom**, separated by spaces or tabs.
XYZ coordinates follow JSON number syntax but also allow a leading `+`.
This exception does not apply to the count or to JSON input. Lines may end
with LF or CRLF. Only blank lines may follow the last atom. Errors are located
at `system.geometry.file`. Lexical and coordinate errors identify the file,
line and column; coincidence can identify a line pair. Both geometry forms
check symbol spelling (one uppercase letter, optionally one lowercase,
e.g. `he` fails); the molecule then checks identity (`Xx` is unknown).

Atom order and the echoed starting positions survive (XYZ becomes inline).
Symmetry projection, optimization trials and final structures, and finite
differences can move nuclei without rewriting that starting geometry. Positions are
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

The request is passed to BLAS even for extended types. A serial BLAS accepts
only 1. OpenBLAS requires a count fitting C++ `int` (typically at most
2147483647); a larger count gives `invalid_input` at `numerics.threads`.
Use `provenance.threads.linear_algebra` for the actual backend count.

The output echoes the thresholds in effect in the top-level `thresholds`
record. An executable that declares no input threshold accepts only `{}`.

The cap limits memory use and computation time. Even within this range,
higher precision makes each number more expensive to store and process.

<a id="output"></a>
## `output`

| Key | Type | Default | Allowed values |
| --- | --- | --- | --- |
| `output.directory` | string | `.` | Nonempty relative path without a `..` component, resolved against the input directory. It must exist and be writable even for inline results; MahoQC does not create it |
| `output.prefix` | string | input file stem; none on stdin | A nonempty plain file name: ASCII letters, digits, `_`, `-`, `.`, not beginning with `.`. Required when the input comes from standard input and a side-car file is written |
| `output.inline_limit` | integer | 1024 | At least 0: largest inline size for arrays that allow either storage form. Some quantities, including M5 gradients, have [fixed storage](outputs.md#side-car-files) |

The derived stem is checked just like an explicit prefix (`invalid_input`
at `output.prefix` even for inline results, for example `bad name.json`).
On stdin a missing prefix fails only on the first side-car. Directory syntax
is checked early, writability late; `mahoqc-gausslet-scf` and `mahoqc-gausslet-mp2` check prefix and writability before the calculation, and `mahoqc-gausslet-cc`, which writes no file, the writability. See [publication and recovery](outputs.md#side-car-files).

Side-car files are named `<prefix>.<quantity>.bin` (or `.txt` for `mpfr`) in
`output.directory`; see [Outputs](outputs.md#side-car-files). An existing file
of the same name is replaced.

<a id="errors-common-to-all-executables"></a>
## Errors common to all executables

The schema and calculation sections below apply to `mahoqc-input`. For the
separate converter request, see [FCIDUMP errors](mahoqc-fcidump.md).

Errors are reported in the error document described under
[Outputs](outputs.md#error-documents), with exit status 1. These examples
cover the common reader and, for producers, side-car publication. Geometry
paths with `atoms` refer to inline input; for XYZ use `system.geometry.file`.

| Condition | Kind | Location | Message |
| --- | --- | --- | --- |
| Malformed JSON | `invalid_input` | `line L, column C` | `JSON: <detail>` |
| `schema` not first | `invalid_input` | `schema` | `The schema record must be the first member of the document` |
| Other schema version | `invalid_input` | `schema.version` | `Schema version 1 is not supported; this program reads version 2` |
| Unknown key | `invalid_input` | the key, for example `numerics.thresholds.x` | `Unknown key "x"` |
| Section of the wrong JSON type | `invalid_input` | the section | `Expected an object, found a number` |
| Unknown scalar type | `invalid_input` | `numerics.scalar_type` | `Unknown scalar type "<name>"; the scalar types are binary32, binary64, binary128, and mpfr` |
| <a id="complex-types"></a>CI, `mahoqc-cc`, `mahoqc-cc-gradient`, and optimization or frequencies with `ccsd` or `ccsd(t)`: one of the names `complex`, `complex_binary32`, `complex_binary64`, `complex_binary128`, `complex_mpfr`, `complex64`, `complex128`. Elsewhere they are unknown types | `unsupported` | `numerics.scalar_type` | `CI requires real orbitals`, `Coupled cluster requires real orbitals` |
| Scalar type not built | `unsupported` | `numerics.scalar_type` | `The scalar type <name> was not built into this program` |
| `precision_bits` for a type other than `mpfr` | `invalid_input` | `numerics.precision_bits` | `precision_bits is given only for the scalar type mpfr` |
| `precision_bits` above 65536 | `invalid_input` | `numerics.precision_bits` | `The precision of mpfr must be at most 65536 bits, not <n>` |
| `precision_bits` below 256 | `invalid_input` | `numerics.precision_bits` | `The precision of mpfr must be at least 256 bits, not <n>` |
| `threads` below 1 | `invalid_input` | `numerics.threads` | `The number of threads must be at least 1` |
| OpenBLAS request above `int` maximum | `invalid_input` | `numerics.threads` | `linalg: the number of back-end threads exceeds the range of int: <n>` |
| `threads` refused by the BLAS (a serial BLAS and `threads` above 1) | `invalid_input` | `numerics.threads` | the message of the linear-algebra layer |
| Missing or unwritable output directory or side-car create/write/rename failure | `io_failure` | `output.directory` | `Cannot write to output directory <dir>` or [publication messages](outputs.md#side-car-files) |
| Output directory with `..` or absolute | `invalid_input` | `output.directory` | `The output directory "<dir>" must be a nonempty relative path without a ".." component` |
| No prefix for standard input when a side-car is written | `invalid_input` | `output.prefix` | `A side-car file is written, so output.prefix must be given when the input arrives on standard input` |
| Malformed symbol | `invalid_input` | `system.geometry.atoms[i].element` | `"<symbol>" is not written as an element symbol` |
| Unknown element | `invalid_input` | `system.geometry.atoms[i].element` | `"<symbol>" is not an element symbol; the elements with atomic numbers 1 to 118 are accepted` |
| Coordinate outside the range of the type | `invalid_input` | `system.geometry.atoms[i].position[k]` | `The number <text> is outside the range of <type>` |
| Electron count overflow | `invalid_input` | `system.charge` | `The charge <Q> gives an electron count outside the range of a signed 64-bit integer` |
| Charge too large | `invalid_input` | `system.charge` | `The charge <Q> exceeds the sum of the nuclear charges, <sum>; the electron count would be <N>` |
| Multiplicity below 1 | `invalid_input` | `system.multiplicity` | `The multiplicity must be at least 1` |
| Parity of multiplicity and electron count | `invalid_input` | `system.multiplicity` | `Multiplicity <M> is not possible with <N> electrons: the electron count and multiplicity - 1 must be both even or both odd` |
| Coincident nuclei | `invalid_input` | `system.geometry.atoms[j]` | `atoms[j] is at the same position as atoms[i] in <type>; two nuclei cannot coincide` |
| Input file unreadable | `io_failure` | `null` | `Not a readable regular file: <path>` |

The complete list of `system` errors, including the range checks of the
nuclear repulsion energy and the binary32 size limit, is in
[`system.md`](../design/system.md#validation-and-errors).
