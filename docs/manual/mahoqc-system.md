# `mahoqc-system`

Verified at M5 part E (2026-12-16, `de5cb5b`): all system samples and
standard input. Earlier checks at M5 part A (commit `bb48440`, 2026-12-14): the commands, examples
and quoted messages of this page were run with a Release build of that commit
(all four scalar types); conditions that this build cannot produce (a scalar
type not built, a serial BLAS, exhausted memory) are stated from the design
documents.

`mahoqc-system` reads a molecular system and writes its nuclear repulsion
energy and its electron counts. It is the executable of the `system` module,
added in milestone M1. It reads no basis-set data, writes no side-car file and
makes no linear-algebra call.

Design: [`docs/design/system.md`](../design/system.md#the-executable-mahoqc-system).
Source: [`apps/system/main.cpp`](../../apps/system/main.cpp).

<a id="usage"></a>
## Usage

```bash
mahoqc-system input.json > output.json
mahoqc-system - < input.json > output.json
```

The common invocation rules, the input directory and the exit status are on
the [input document](input-document.md#invocation) page.

<a id="input"></a>
## Input

The `mahoqc-input` document, version 2, with no keys of its own. Every key
`mahoqc-system` accepts:

| Key | Type | Default | Allowed values and notes |
| --- | --- | --- | --- |
| `schema.name` | string | required | `mahoqc-input` |
| `schema.version` | integer | required | `2` |
| `system.geometry.unit` | string | `angstrom` | `angstrom`, `bohr` (inline geometry) |
| `system.geometry.atoms` | array | required (inline form) | Objects with `element` (symbol of $Z = 1$ to 118) and `position` (three reals in `unit`) |
| `system.geometry.file` | string | required (file form) | XYZ file in angstrom, relative to the input directory |
| `system.charge` | integer | required | Leaves a nonnegative electron count |
| `system.multiplicity` | integer | required | $\mathcal M \ge 1$, $\mathcal M - 1 \le N$, same parity as $N$ |
| `numerics.scalar_type` | string | required | `binary32`, `binary64`, `binary128`, `mpfr` (as built) |
| `numerics.precision_bits` | integer | 256 | `mpfr` only; 256 to 65536 inclusive |
| `numerics.threads` | integer | 1 | At least 1; sets the BLAS thread count recorded in the provenance (no linear algebra is done) |
| `numerics.thresholds` | object | `{}` | Must be empty: `mahoqc-system` defines no threshold |
| `output.directory`, `output.prefix`, `output.inline_limit` | | `.`, input file name, 1024 | The directory must exist and be writable even though no side-car file is written |
| `method` | object | absent | Passed through: not interpreted, echoed as given |
| `basis` | object | absent | Passed through |
| `symmetry` | object | absent | Passed through |

The meaning of the common keys, the XYZ format and the number rules are on the
[input document](input-document.md) page. Because `method`, `basis` and
`symmetry` are passed through, the complete input of a `mahoqc-scf` run can be
given to `mahoqc-system` unchanged.

<a id="validation-order"></a>
### Validation order

1. The document: JSON syntax, `schema` first and at version 2, unknown keys.
2. `numerics`: scalar type (known, then built), `precision_bits`, `threads`,
   `thresholds`; then `output`. The thread count is passed to the BLAS
   library before the scalar type is selected.
3. `system` in the working scalar type: the geometry (unit, atoms, element
   symbols as strings, coordinates converted to bohr and range-checked),
   charge, multiplicity, and the kinds of `method`, `basis` and `symmetry`.
4. The molecule: element symbols atom by atom, then the electron count and
   multiplicity (charge, $N \ge 0$, $\mathcal M - 1 \le N$, parity), then
   coincident nuclei pair by pair.
5. The nuclear repulsion energy: in `binary32` the size limit first, then the
   range checks pair by pair.
6. A missing or unwritable output directory gives `io_failure` at `output.directory`.

The first violation stops the run, so one input always gives the same error.

<a id="output"></a>
## Output

`provenance.program` is `mahoqc-system`, `thresholds` is `{}`,
`provenance.data_files` is `[]` and `run.data_directory` is `null`. `results`:

| Member | Content | Unit |
| --- | --- | --- |
| `nuclear_repulsion_energy` | $E_{\mathrm{nuc}}$, a quantity `{"value": ..., "unit": "hartree"}` | `hartree` |
| `electron_count` | $N$, integer | none |
| `alpha_electron_count` | $N_{\alpha}$, integer | none |
| `beta_electron_count` | $N_{\beta}$, integer | none |

For the hydrogen molecule at 1.4 bohr ([sample](../../samples/M000001/h2-inline-bohr/README.md)),
binary64:

```json
"results": {
  "nuclear_repulsion_energy": { "value": 7.142857142857143e-01, "unit": "hartree" },
  "electron_count": 2,
  "alpha_electron_count": 1,
  "beta_electron_count": 1
}
```

The same input gives `7.1428573e-01` in `binary32`,
`"7.14285714285714285714285714285714299e-01"` in `binary128`, and a string of
79 significant digits in `mpfr` at 256 bits. A single atom gives `0e+00`. The
common members of the output are described under [Outputs](outputs.md).

<a id="warnings-errors-and-exit-status"></a>
## Warnings, errors and exit status

`mahoqc-system` issues no warnings. The exit status is 0 on success and 1 on
any error. Besides the common errors of the [input document](input-document.md#errors-common-to-all-executables):

| Condition | Kind | Location |
| --- | --- | --- |
| `numerics.thresholds` not empty | `invalid_input` | `numerics.thresholds.<name>` (`Unknown key "<name>"`) |
| Unknown element, charge too large, multiplicity below 1, $\mathcal M - 1 > N$, parity | `invalid_input` | `system.geometry.atoms[i].element`, `system.charge`, `system.multiplicity` |
| Coincident nuclei in the working type | `invalid_input` | `system.geometry.atoms[j]` (inline) or `system.geometry.file` |
| A squared distance below the smallest normal number or not finite | `invalid_input` | `system.geometry.atoms[j]` or `system.geometry.file` |
| The energy exceeds the range of the type | `invalid_input` | `system.geometry` |
| More than 58 atoms in `binary32` | `invalid_input` | `system.geometry` |
| Wrong number of command-line arguments | `invalid_input` | `null` |

The messages are listed in [`system.md`](../design/system.md#validation-and-errors).

<a id="limits-per-scalar-type"></a>
## Limits per scalar type

| Scalar type | Limit |
| --- | --- |
| `binary32` | At most **58 atoms**. The a priori relative error bound of the energy, $(m + 6)u / (1 - (m + 6)u)$ with $m$ the number of atom pairs and $u = 2^{-24}$, must not exceed $10^{-4}$ (owner decision of 2026-12-08). A larger molecule is refused; the electron counts alone are not affected by the limit, but the run stops |
| `binary64` | No size limit. The relative error bound is about $6 \times 10^{-13}$ for 100 atoms |
| `binary128`, `mpfr` | No size limit |
| All | Coincidence is decided in the working type: two positions whose decimal texts differ may coincide in `binary32` and not in `binary64` |

The error analysis is in [`system.md`](../design/system.md#precision); the
measured binary32 errors are in [`docs/verification/system.md`](../verification/system.md#binary32-adequacy).

<a id="examples"></a>
## Examples

Samples (inputs only), under [`samples/M000001/`](../../samples/M000001/README.md):

| Sample | Shows |
| --- | --- |
| [`h2-inline-bohr`](../../samples/M000001/h2-inline-bohr/README.md) | Inline geometry in bohr |
| [`water-xyz-file`](../../samples/M000001/water-xyz-file/README.md) | Geometry from an XYZ file |
| [`oxygen-triplet`](../../samples/M000001/oxygen-triplet/README.md) | Multiplicity 3: $N_{\alpha} - N_{\beta} = 2$ |
| [`water-cation-mpfr`](../../samples/M000001/water-cation-mpfr/README.md) | Charge, doublet, `mpfr` at 256 bits |

Regression cases with reference values, under
[`regressions/M000001/`](../../regressions/M000001/README.md): `system-h-doublet`,
`system-h-cation`, `system-h2-singlet`, `system-h2-cation`,
`system-water-singlet`, `system-water-anion`, `system-o2-triplet`,
`system-benzene-singlet`, `system-uf6-singlet`, `system-og-singlet`.

<a id="nuclear-repulsion-energy-and-electron-counts"></a>
## Nuclear repulsion energy and electron counts

<a id="details"></a>
### Details

The nuclear repulsion energy is the Coulomb energy of point nuclei of charge
$Z_A$, summed over unordered pairs in input order by recursive summation in
the working type, without compensation. The electron count is
$N = \sum_A Z_A - \mathcal Q$, and the spin counts follow from the multiplicity
in the high-spin convention. No gradient is written by this executable; the
nuclear repulsion gradient exists in the library from M5 part A
([manual index](README.md#library-level-features)).

<a id="derivation"></a>
### Derivation

- Nuclear charge and distances: [`GEO-EQ-001`](../formulation/system/molecular-system.md#geo-eq-001),
  [`GEO-EQ-002`](../formulation/system/molecular-system.md#geo-eq-002),
  distinct positions [`GEO-EQ-003`](../formulation/system/molecular-system.md#geo-eq-003).
- Nuclear repulsion energy [`GEO-EQ-004`](../formulation/system/molecular-system.md#geo-eq-004),
  derived from the Coulomb law in SI units through
  [`GEO-EQ-101`](../derivations/system/nuclear-repulsion.md#geo-eq-101) to
  [`GEO-EQ-109`](../derivations/system/nuclear-repulsion.md#geo-eq-109).
- Electron count [`GEO-EQ-005`](../formulation/system/molecular-system.md#geo-eq-005),
  spin counts [`GEO-EQ-009`](../formulation/system/molecular-system.md#geo-eq-009) and
  [`GEO-EQ-010`](../formulation/system/molecular-system.md#geo-eq-010), admissibility
  [`GEO-EQ-011`](../formulation/system/molecular-system.md#geo-eq-011), derived in
  [`GEO-EQ-151`](../derivations/system/electron-counts.md#geo-eq-151) to
  [`GEO-EQ-163`](../derivations/system/electron-counts.md#geo-eq-163).
- Design: [`docs/design/system.md`](../design/system.md) (evaluation order,
  precision, binary32 size limit, range checks); units and constants:
  [`docs/design/units-and-constants.md`](../design/units-and-constants.md).
- Symbolic verification: [`tools/symbolic/verify_system.py`](../../tools/symbolic/verify_system.py).

<a id="basis"></a>
### Basis

- Element symbols and atomic numbers: IUPAC, *Periodic Table of the
  Elements*, version dated 4 May 2022
  ([bibliography](../references/bibliography.md#iupac-periodic-table-2022); no DOI).
- Hartree energy and Bohr radius: P. J. Mohr, D. B. Newell, B. N. Taylor and
  E. Tiesinga, CODATA recommended values: 2022, DOI
  [`10.1063/5.0279860`](https://doi.org/10.1063/5.0279860)
  ([bibliography](../references/bibliography.md#codata-2022)).
- Nucleus–nucleus repulsion, multiplicity and spin projections: P.-F. Loos,
  *Many Electrons, One Determinant* (2026), arXiv:2611.03680v1
  ([bibliography](../references/bibliography.md#loos-2026); no DOI).
- Verification record: [`docs/verification/system.md`](../verification/system.md)
  (source fidelity, symbolic checks, exact rational and 2000-bit oracles,
  binary32 adequacy, black-box comparison).
