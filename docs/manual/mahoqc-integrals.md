# `mahoqc-integrals`

Verified at M11

`mahoqc-integrals` builds a Gaussian basis on a molecule and writes the
overlap, kinetic-energy, nuclear-attraction and electron-repulsion integrals
over Cartesian and/or real solid-harmonic functions. It is the executable of
the `integrals` module (with the `basis` module), added in milestone M2.

Design: [`docs/design/integrals.md`](../design/integrals.md#the-executable-mahoqc-integrals)
and [`docs/design/basis.md`](../design/basis.md).
Source: [`apps/integrals/main.cpp`](../../apps/integrals/main.cpp).

<a id="usage"></a>
## Usage

```bash
mahoqc-integrals input.json > output.json
```

Arrays larger than `output.inline_limit` are written to side-car files in
`output.directory`, which must exist. The common invocation rules are on the
[input document](input-document.md#invocation) page.

<a id="input"></a>
## Input

Every key `mahoqc-integrals` accepts:

| Key | Type | Default | Allowed values and notes |
| --- | --- | --- | --- |
| `schema.name`, `schema.version` | string, integer | required | `mahoqc-input`, `2` |
| `system.geometry.unit` | string | `angstrom` | `angstrom`, `bohr` |
| `system.geometry.atoms` | array | required (inline form) | Objects with `element` and `position` |
| `system.geometry.file` | string | required (file form) | XYZ file in angstrom |
| `system.charge`, `system.multiplicity` | integer | required | As for [`mahoqc-system`](mahoqc-system.md#input); the integrals do not depend on them, but they are validated |
| `basis` | object | **required** | [The basis section](#the-basis-section) |
| `basis.name` | string | one of `name`, `shells` | A basis set of the data directory, case-insensitive for lookup only; [SCF restart](mahoqc-scf.md#guess-and-restart) requires identical spelling |
| `basis.shells` | array | one of `name`, `shells` | Inline shells: objects with `atom`, `angular_momentum`, `exponents`, `coefficients` |
| `basis.functions` | string | `both` | `cartesian`, `spherical`, `both` |
| `numerics.scalar_type` | string | required | `binary32`, `binary64`, `binary128`, `mpfr` (as built) |
| `numerics.precision_bits` | integer | 256 | `mpfr` only; 256 to 65536 inclusive |
| `numerics.threads` | integer | 1 | [BLAS thread request and limits](input-document.md#numerics) |
| `numerics.thresholds` | object | `{}` | Must be empty: the Boys-function and range thresholds are functions of the precision, not options |
| `output.directory` | string | `.` | Existing writable directory, relative, without `..`, even for inline results |
| `output.prefix` | string | input stem (none on stdin) | [Plain file name](input-document.md#output); required for standard input when a side-car is written |
| `output.inline_limit` | integer | 1024 | Nonnegative maximum number of elements per inline integral array |
| `method` | object | absent | Passed through, echoed as given |
| `symmetry` | object | absent | Passed through, echoed as given |

The common keys are described on the [input document](input-document.md) page.

<a id="the-basis-section"></a>
### The basis section

Give exactly one of `name` and `shells`.

```json
"basis": { "name": "sto-3g", "functions": "spherical" }
```

```json
"basis": {
  "functions": "spherical",
  "shells": [
    { "atom": 0, "angular_momentum": 0, "exponents": ["1.375", "0.34375"], "coefficients": ["0.5625", "0.4375"] },
    { "atom": 0, "angular_momentum": 2, "exponents": ["0.8125"], "coefficients": ["1"] }
  ]
}
```

| Shell key | Type | Allowed values |
| --- | --- | --- |
| `atom` | integer | Position of the atom in the geometry, from 0. Shells are listed in nondecreasing order of `atom`; an atom may have no shell |
| `angular_momentum` | integer | $0 \le \ell \le 6$ |
| `exponents` | array of reals (numbers or strings) | Positive; nonempty |
| `coefficients` | array of reals (numbers or strings) | Same length as `exponents`; at least one nonzero. They multiply **normalized primitives**; MahoQC normalizes the contracted function |

The contraction must have positive norm. For instance exponents `[1,1]`
and coefficients `[1,-1]` cancel (`invalid_input` at `basis.shells[0]` for
the first shell). An empty shell array instead gives zero function counts
and zero-size arrays here; it is not a usable SCF basis.

`functions` selects which integrals are computed: `cartesian` (all
$(\ell + 1)(\ell + 2)/2$ Cartesian components of each shell), `spherical`
($2\ell + 1$ real solid harmonics), or `both`. The choice applies to every
shell, whatever the `function_type` recorded in the published basis-set data.

<a id="basis-sets"></a>
### Basis sets

A named basis set is read at run time from the basis-set data directory
([Installation](installation.md#basis-set-data)): the directory named by
`MAHOQC_BASIS_DATA_DIR` (nonempty absolute path, no fallback) or, if unset,
the configured path relative to the running executable's directory
(default `../share/mahoqc/basis/bse`). The data files are
version 1 of the [Basis Set Exchange](../references/bibliography.md#pritchard-2019),
stored unchanged and verified by SHA-256 against their provenance records
before use. At this revision the data directory holds:

| Name | Basis Set Exchange name and version | Notes | Original publications (H to Ne) |
| --- | --- | --- | --- |
| `sto-3g` | STO-3G, 1 | H to Xe ($Z = 1$ to 54) | Hehre, Stewart and Pople (1969), DOI [`10.1063/1.1672392`](https://doi.org/10.1063/1.1672392); Hehre, Ditchfield, Stewart and Pople (1970), DOI [`10.1063/1.1673374`](https://doi.org/10.1063/1.1673374) |
| `6-31g` | 6-31G, 1 | H to Kr ($Z = 1$ to 36) | Ditchfield, Hehre and Pople (1971), DOI [`10.1063/1.1674902`](https://doi.org/10.1063/1.1674902); Hehre, Ditchfield and Pople (1972), DOI [`10.1063/1.1677527`](https://doi.org/10.1063/1.1677527); Dill and Pople (1975), DOI [`10.1063/1.430801`](https://doi.org/10.1063/1.430801); Binkley and Pople (1977), DOI [`10.1063/1.433929`](https://doi.org/10.1063/1.433929) |
| `6-31g*` | 6-31G\*, 1 | H to Kr; polarization $d$ shells published as Cartesian | The 6-31G publications and Hariharan and Pople (1973), DOI [`10.1007/bf00533485`](https://doi.org/10.1007/bf00533485) |
| `cc-pvdz` | cc-pVDZ, 1 | H to Kr except K ($Z = 19$); general contractions | Dunning (1989), DOI [`10.1063/1.456153`](https://doi.org/10.1063/1.456153); Woon and Dunning (1994), DOI [`10.1063/1.466439`](https://doi.org/10.1063/1.466439); Prascher et al. (2011), DOI [`10.1007/s00214-010-0764-0`](https://doi.org/10.1007/s00214-010-0764-0) |

The publications of every element are in the `.references.json` file next to
each data file and in the [bibliography](../references/bibliography.md#basis-set-publications).
An unknown name is refused with the list of names of the data directory.
Elements with effective core potentials or Slater-type functions are refused
as `unsupported`.

<a id="validation-order"></a>
### Validation order

1. After JSON parsing a nonempty `numerics.thresholds` object is refused
   before the [common envelope](input-document.md#top-level-sections),
   which checks section types but not whether `basis` is present.
2. `system` (geometry, charge, multiplicity), then the presence of `basis`.
3. The molecule, as for [`mahoqc-system`](mahoqc-system.md#validation-order).
4. The basis section: form (object, unknown keys, exactly one of `name` and
   `shells`, `functions`); then, for a name, the data directory, index,
   provenance record, SHA-256 and format, and the elements nucleus by
   nucleus. Inline shell syntax (including nonnegative angular momentum
   and decimal lists) is parsed before evaluation checks such as atom
   bounds, order, exponent positivity and contraction normalization.
5. The integrals, block by block; range checks per block.
6. [Publishing side-cars](outputs.md#side-car-files) and checking the directory.

<a id="output"></a>
## Output

On success `input.basis` includes `functions` for named and inline bases.
If omitted it is appended as `"both"`. Earlier M2 output omitted this
default while computing the same two sets of integrals.

`provenance.program` is `mahoqc-integrals`; `provenance.data_files` lists the
basis-set file read; `warnings` is empty. `thresholds` reports the algorithmic
thresholds of the run, which depend only on the precision $p$:

| Member | Meaning | binary64 value |
| --- | --- | --- |
| `boys_asymptotic_minimum_argument` | Integer $w_p$: the smallest Boys argument at which the asymptotic branch is used | `21` |
| `boys_series_relative_tolerance` | $2^{-(p+1)}$: truncation tolerance of the Boys series | `5.551115123125783e-17` |
| `range_minimum_magnitude` | $t_{\min}$: smallest admissible magnitude of a checked intermediate | `2.2250738585072014e-308` |
| `range_cofactor_limit` | $2^{p}$: limit of a prefactor cofactor | `9.007199254740992e+15` |

In `binary32` the values are `11`, `2.9802322e-08`, `1.1754944e-38`,
`1.6777216e+07`; in `binary128` `41`; in `mpfr` at 256 bits `91`.

`results`:

| Member | Content |
| --- | --- |
| `basis.name` | The name as given, or `null` for inline shells |
| `basis.data` | `bse_name`, `bse_version`, `sha256` of the data file, or `null` for inline shells |
| `basis.function_kinds` | `["cartesian"]`, `["spherical"]` or both |
| `basis.cartesian_function_count`, `basis.spherical_function_count` | $K$ of each kind (both always reported) |
| `basis.shells` | One object per shell in order: `atom`, `angular_momentum`, `primitive_count` (after primitives with zero coefficient are dropped), `function_type` (the `function_type` text of the data entry, or `null`), `first_cartesian_function`, `first_spherical_function` |
| `cartesian` | When Cartesian functions are requested: `overlap` (`dimensionless`), `kinetic_energy`, `nuclear_attraction` (`hartree`), each $K \times K$, and `electron_repulsion` (`hartree`), $K \times K \times K \times K$ |
| `spherical` | The same four arrays over solid-harmonic functions |

Functions are numbered from 0 by atom, by shell, and within a shell in the
Cartesian order of [`GBS-EQ-003`](../formulation/basis/gaussian-basis.md#gbs-eq-003)
($x, y, z$ for $p$; $xx, xy, xz, yy, yz, zz$ for $d$) or the solid-harmonic order
of [`GBS-EQ-012`](../formulation/basis/gaussian-basis.md#gbs-eq-012)
(descending $m$: $x, z, y$ for $p$). Element $(\mu, \nu, \lambda, \kappa)$ of
`electron_repulsion` is the chemists' integral $(\mu\nu|\lambda\kappa)$, stored
first index fastest. The full tensor is written, unpacked (`symmetry: none`).

An array with more than `output.inline_limit` elements is a side-car named
`<prefix>.<kind>_<array>.<ext>`, for example
`water-sto3g.spherical_electron_repulsion.bin`. With the default limit of 1024,
matrices are inline up to $K = 32$ and the repulsion tensor up to $K = 5$.
Side-car format: [Outputs](outputs.md#side-car-files).

<a id="warnings-errors-and-exit-status"></a>
## Warnings, errors and exit status

No warnings are issued. The exit status is 0 on success and 1 on any error.
Besides the [common errors](input-document.md#errors-common-to-all-executables)
and the **molecule** errors of [`mahoqc-system`](mahoqc-system.md#warnings-errors-and-exit-status).
Nuclear repulsion is not computed; its range checks and 58-nucleus binary32
guard do not apply:

| Condition | Kind | Location | Message (observed) |
| --- | --- | --- | --- |
| No `basis` section | `invalid_input` | `basis` | `mahoqc-integrals requires a "basis" section` |
| `numerics.thresholds` not empty | `invalid_input` | `numerics.thresholds` | `mahoqc-integrals defines no input thresholds` |
| Neither or both of `name`, `shells` | `invalid_input` | `basis` | `The basis section must give either "name" or "shells"` |
| Bad `functions` | `invalid_input` | `basis.functions` | `"functions" must be "cartesian", "spherical", or "both"` |
| Unknown basis-set name | `invalid_input` | `basis.name` | `"<name>" is not a basis set of the data directory <path>; available: 6-31g, 6-31g*, cc-pvdz, sto-3g` |
| Element without data in the basis set | `invalid_input` | `basis.name` | `The basis set "<name>" has no functions for <symbol> (atoms[i])` |
| $\ell > 6$ | `unsupported` | `basis.name` or `basis.shells[s].angular_momentum` | `Angular momentum 7 is not supported; the largest supported is 6` |
| Effective core potential or Slater functions | `unsupported` | `basis.name` | |
| Exponent not positive | `invalid_input` | `basis.shells[s].exponents[g]` | `An exponent must be positive` |
| Bad atom index or order, empty or unequal lists, all coefficients zero | `invalid_input` | `basis.shells[s]...` | |
| `MAHOQC_BASIS_DATA_DIR` not absolute | `io_failure` | `basis.name` | `MAHOQC_BASIS_DATA_DIR must be an absolute path to the basis-set data directory; it is "<value>"` |
| Data directory missing | `io_failure` | `basis.name` | `The basis-set data directory <path> (from MAHOQC_BASIS_DATA_DIR) does not exist or is not a directory` |
| Data file does not match its provenance record | `invalid_input` | `basis.name` | `The basis-set file <path> does not match its provenance record: ...` |
| An intermediate leaves the range of the scalar type | `numerical_failure` | `basis.shells[s]` or `basis.name` | `The integrals of shells <i>, <j>[, <k>, <l>] leave the range of <type> at <quantity>; use a wider type` |
| $K^4$ too large to index | `invalid_input` | `basis` | |
| Output directory missing or not writable, or side-car creation, write or rename failed | `io_failure` | `output.directory` | `Cannot write to output directory <dir>` or [publication messages](outputs.md#side-car-files) |
| Out of memory | `internal_error` | `null` | `out of memory` |

The complete tables are in [`integrals.md`](../design/integrals.md#validation-and-errors)
and [`basis.md`](../design/basis.md#validation-and-errors).

<a id="limits-per-scalar-type"></a>
## Limits per scalar type

| Scalar type | Limit |
| --- | --- |
| All | $\ell \le 6$; the full $K^4$ repulsion tensor is held in memory ($10^8$ elements, 800 MB in binary64, for $K = 100$); no screening |
| `binary32` | Refuses blocks whose intermediates leave its range (`numerical_failure`), in particular heavy-atom basis sets: two zinc atoms 4.5 bohr apart in STO-3G are refused at `prefactor cofactor` (owner decision of 2026-12-10). Accepted results lie within the a priori bounds of the design; no tighter accuracy is promised |
| `binary64` | Refused only for extreme inputs (for example a $g$ and an $s$ shell with exponent $10^4$ 3 bohr apart) |
| `binary128`, `mpfr` | The range checks are not reached by physical input |

The bounds are derived in [`integrals.md`](../design/integrals.md#precision)
and [`integrals.md`](../design/integrals.md#range-of-the-scalar-type); the
measured errors per type are in
[`docs/verification/integrals.md`](../verification/integrals.md#precision-per-scalar-type).

<a id="examples"></a>
## Examples

Samples, under [`samples/M000002/`](../../samples/M000002/README.md):

| Sample | Shows |
| --- | --- |
| [`water-sto3g-integrals`](../../samples/M000002/water-sto3g-integrals/README.md) | Named basis set, both kinds, side-cars in `integrals/` with prefix `water-sto3g` |
| [`h2-inline-d-shells`](../../samples/M000002/h2-inline-d-shells/README.md) | Inline shells with a $d$ shell, everything inline (`inline_limit` 100000) |
| [`water-ccpvdz-mpfr`](../../samples/M000002/water-ccpvdz-mpfr/README.md) | cc-pVDZ in `mpfr` at 256 bits, text side-cars |

For `water-sto3g-integrals` the directory `integrals/` must be created first;
without it the run fails with `io_failure`. With it, the run writes
`integrals/water-sto3g.cartesian_electron_repulsion.bin` and
`integrals/water-sto3g.spherical_electron_repulsion.bin` (7 functions of each
kind) and keeps the six $7 \times 7$ matrices inline.

Regression cases, under [`regressions/M000002/`](../../regressions/M000002/README.md):
`integrals-h-s-analytic`, `integrals-h-inline-l6`, `integrals-h2-inline-d`,
`integrals-h2-inline-f`, `integrals-h2-sto3g`, `integrals-water-sto3g`,
`integrals-water-631g`, `integrals-water-ccpvdz`, `integrals-znh-sto3g`, and
`integrals-zn2-sto3g` (the expected `binary32` refusal).

<a id="gaussian-basis-functions"></a>
## Gaussian basis functions

### Details

A shell is a contraction of primitive Cartesian Gaussians on one nucleus.
Each Cartesian component, and each real solid harmonic, is normalized to unit
norm; the input coefficients refer to normalized primitives. Solid harmonics
are formed from the Cartesian functions by an exact transformation matrix.

### Derivation

- Primitive and contracted functions, component order and normalization:
  [`GBS-EQ-001`](../formulation/basis/gaussian-basis.md#gbs-eq-001) to
  [`GBS-EQ-008`](../formulation/basis/gaussian-basis.md#gbs-eq-008),
  unit norm [`GBS-EQ-018`](../formulation/basis/gaussian-basis.md#gbs-eq-018);
  derived in [`GBS-EQ-101`](../derivations/basis/gaussian-basis-functions.md#gbs-eq-101)
  to [`GBS-EQ-107`](../derivations/basis/gaussian-basis-functions.md#gbs-eq-107).
- Real solid harmonics and the transformation:
  [`GBS-EQ-009`](../formulation/basis/gaussian-basis.md#gbs-eq-009) to
  [`GBS-EQ-017`](../formulation/basis/gaussian-basis.md#gbs-eq-017), derived in
  [`GBS-EQ-108`](../derivations/basis/gaussian-basis-functions.md#gbs-eq-108) to
  [`GBS-EQ-119`](../derivations/basis/gaussian-basis-functions.md#gbs-eq-119).
- Design: [`docs/design/basis.md`](../design/basis.md) (limits, data
  directory, reading, validation).
- Symbolic verification: [`tools/symbolic/verify_gaussian_basis.py`](../../tools/symbolic/verify_gaussian_basis.py).

### Basis

- T. Helgaker, P. Jørgensen and J. Olsen, *Molecular Electronic-Structure
  Theory*, Wiley (2000), DOI [`10.1002/9781119019572`](https://doi.org/10.1002/9781119019572)
  ([bibliography](../references/bibliography.md#helgaker-jorgensen-olsen-mest)).
- P.-F. Loos, *Many Electrons, One Determinant* (2026), arXiv:2611.03680v1
  ([bibliography](../references/bibliography.md#loos-2026)).
- Basis-set data: B. P. Pritchard, D. Altarawy, B. Didier, T. D. Gibson and
  T. L. Windus, New Basis Set Exchange (2019), DOI
  [`10.1021/acs.jcim.9b00725`](https://doi.org/10.1021/acs.jcim.9b00725)
  ([bibliography](../references/bibliography.md#pritchard-2019)), and the
  original publications listed under [Basis sets](#basis-sets).
- Verification record: [`docs/verification/basis.md`](../verification/basis.md)
  (including the source fidelity of the imported data).

<a id="one--and-two-electron-integrals"></a>
## One- and two-electron integrals

### Details

The integrals are evaluated by the McMurchie–Davidson method: Gaussian
products are expanded in Hermite Gaussians, and the Coulomb integrals reduce
to Hermite Coulomb integrals over the Boys function. The Boys function is
evaluated by a convergent series or, for large arguments, an asymptotic
expansion, with the switch and truncation derived from the precision of the
type. Every intermediate that can leave the range of the scalar type is
checked, and a block that cannot be computed within its error bound is
refused rather than returned inaccurately.

### Derivation

- Gaussian product and Hermite expansion: [`GPT-EQ-001`](../formulation/integrals/molecular-integrals.md#gpt-eq-001)
  to [`GPT-EQ-005`](../formulation/integrals/molecular-integrals.md#gpt-eq-005),
  [`HER-EQ-001`](../formulation/integrals/molecular-integrals.md#her-eq-001) to
  [`HER-EQ-013`](../formulation/integrals/molecular-integrals.md#her-eq-013);
  derived in [`hermite-gaussians.md`](../derivations/integrals/hermite-gaussians.md#gpt-eq-101).
- Overlap [`OVL-EQ-001`](../formulation/integrals/molecular-integrals.md#ovl-eq-001)
  to [`OVL-EQ-003`](../formulation/integrals/molecular-integrals.md#ovl-eq-003),
  kinetic energy [`KIN-EQ-001`](../formulation/integrals/molecular-integrals.md#kin-eq-001)
  to [`KIN-EQ-003`](../formulation/integrals/molecular-integrals.md#kin-eq-003),
  nuclear attraction [`NAI-EQ-001`](../formulation/integrals/molecular-integrals.md#nai-eq-001)
  and [`NAI-EQ-002`](../formulation/integrals/molecular-integrals.md#nai-eq-002);
  derived in [`one-electron-integrals.md`](../derivations/integrals/one-electron-integrals.md#ovl-eq-101).
- Electron repulsion [`ERI-EQ-001`](../formulation/integrals/molecular-integrals.md#eri-eq-001)
  to [`ERI-EQ-005`](../formulation/integrals/molecular-integrals.md#eri-eq-005);
  derived in [`electron-repulsion.md`](../derivations/integrals/electron-repulsion.md#eri-eq-101).
- Contraction and transformation of integrals: [`GBS-EQ-019`](../formulation/basis/gaussian-basis.md#gbs-eq-019)
  to [`GBS-EQ-021`](../formulation/basis/gaussian-basis.md#gbs-eq-021),
  [`GBS-EQ-016`](../formulation/basis/gaussian-basis.md#gbs-eq-016),
  [`GBS-EQ-017`](../formulation/basis/gaussian-basis.md#gbs-eq-017).
- Boys function: [`BOY-EQ-001`](../formulation/integrals/boys-function.md#boy-eq-001)
  to [`BOY-EQ-017`](../formulation/integrals/boys-function.md#boy-eq-017),
  derived in [`boys-function.md`](../derivations/integrals/boys-function.md#boy-eq-101).
- Design: [`docs/design/integrals.md`](../design/integrals.md) (evaluation
  order, Boys function, precision, range of the scalar type, memory).
- Symbolic verification: [`verify_hermite.py`](../../tools/symbolic/verify_hermite.py),
  [`verify_integrals.py`](../../tools/symbolic/verify_integrals.py),
  [`verify_boys.py`](../../tools/symbolic/verify_boys.py).

### Basis

- L. E. McMurchie and E. R. Davidson, One- and two-electron integrals over
  Cartesian Gaussian functions, *J. Comput. Phys.* 26, 218–231 (1978), DOI
  [`10.1016/0021-9991(78)90092-x`](https://doi.org/10.1016/0021-9991(78)90092-x)
  ([bibliography](../references/bibliography.md#mcmurchie-davidson-1978)).
- S. F. Boys, Electronic wave functions—I, *Proc. R. Soc. Lond. A* 200,
  542–554 (1950), DOI [`10.1098/rspa.1950.0036`](https://doi.org/10.1098/rspa.1950.0036)
  ([bibliography](../references/bibliography.md#boys-1950)).
- T. Helgaker, P. Jørgensen and J. Olsen (2000), Chapters 6 and 9
  ([bibliography](../references/bibliography.md#helgaker-jorgensen-olsen-mest)).
- Independent oracles used in verification (not in the production path):
  S. Obara and A. Saika (1986), DOI [`10.1063/1.450106`](https://doi.org/10.1063/1.450106)
  ([bibliography](../references/bibliography.md#obara-saika-1986)), and
  M. Head-Gordon and J. A. Pople (1988), DOI [`10.1063/1.455553`](https://doi.org/10.1063/1.455553)
  ([bibliography](../references/bibliography.md#head-gordon-pople-1988)).
- Verification record: [`docs/verification/integrals.md`](../verification/integrals.md)
  (independent oracles, Boys-function references, precision per scalar type,
  black-box comparison with PySCF 2.15.1).
