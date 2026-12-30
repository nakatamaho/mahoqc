# `mahoqc-symmetry`

Verified at M10

`mahoqc-symmetry` detects the point group of a molecule, projects the
geometry onto it, computes the species (irreducible representations) of the
working group, and, when a basis is given, builds the symmetry-adapted
orbital basis. It runs no SCF and computes no electron-repulsion integrals.
It is the executable of the `symmetry` module, added in milestone M4
(parts A and B). Use it to inspect a geometry and to discover the species
labels and capacities needed for fixed occupations in
[`mahoqc-scf`](mahoqc-scf.md).

Design: [`docs/design/symmetry.md`](../design/symmetry.md#input-and-catalogue-discovery).
Source: [`apps/symmetry/main.cpp`](../../apps/symmetry/main.cpp),
[`apps/common/symmetry.hpp`](../../apps/common/symmetry.hpp),
[`apps/symmetry/catalogue.hpp`](../../apps/symmetry/catalogue.hpp).

<a id="usage"></a>
## Usage

```bash
mahoqc-symmetry input.json > output.json
```

<a id="input"></a>
## Input

Every key `mahoqc-symmetry` accepts:

| Key | Type | Default | Allowed values and notes |
| --- | --- | --- | --- |
| `schema.name`, `schema.version` | string, integer | required | `mahoqc-input`, `2` |
| `system.geometry` (`unit`, `atoms` with `element` and `position`, or `file`) | object | required | As on the [input document](input-document.md#geometry) page |
| `system.charge`, `system.multiplicity` | integer | required | Validated as for [`mahoqc-system`](mahoqc-system.md#input); they do not affect the result |
| `symmetry.point_group` | string | absent | Requested invariance ([Symmetry](symmetry.md#requested-point-group)) |
| `symmetry.subgroup` | string or object | absent | A name (`C1`, `Cs`, `Ci`, `C2`, `C2v`, `C2h`, `D2`, `D2h`) or an object `{"generators": [i, ...]}` with the single key `generators` ([Symmetry](symmetry.md#subgroup-selection)) |
| `basis.name` | string | absent | Optional; a basis-set name, as for [`mahoqc-integrals`](mahoqc-integrals.md#the-basis-section). With a basis the adapted basis is computed |
| `basis.shells` | array | absent | Optional, instead of `name`: inline shells with `atom`, `angular_momentum`, `exponents`, `coefficients`, as for [`mahoqc-integrals`](mahoqc-integrals.md#the-basis-section) |
| `basis.functions` | string | `spherical` | `cartesian` or `spherical`; `both` is refused |
| `numerics.scalar_type` | string | required | `binary32`, `binary64`, `binary128`, `mpfr` (as built) |
| `numerics.precision_bits` | integer | 256 | `mpfr` only; 256 to 65536 inclusive |
| `numerics.threads` | integer | 1 | [BLAS thread request and limits](input-document.md#numerics) |
| `numerics.thresholds.symmetry_distance` | real | $16 e^{3/4} L$ | Detection tolerance in bohr ([Symmetry](symmetry.md#detection-tolerance)) |
| `numerics.thresholds.overlap_eigenvalue` | real | $64e$ | Only with a basis: overlap eigenvalue cutoff, as in `mahoqc-scf` |
| `output.directory`, `output.prefix`, `output.inline_limit` | string, string, integer | `.`, [plain input stem](input-document.md#output) (none on stdin), 1024 | `adapted_coefficients` is a side-car above the inline limit |

Refused, because symmetry is always applied here and no SCF is run: the
top-level `method` (`Unknown key "method"`), and `symmetry.enabled` and
`symmetry.occupations` (`Unknown key ...` at `symmetry.<key>`).
`overlap_eigenvalue` without a basis is an unknown threshold.

Example ([`samples/M000004/sym-detect-methane`](../../samples/M000004/sym-detect-methane/README.md)):

```json
{
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"geometry": {"file": "methane.xyz"}, "charge": 0, "multiplicity": 1},
  "numerics": {"scalar_type": "binary64", "threads": 1}
}
```

<a id="validation-order"></a>
### Validation order

1. The document: top-level keys (`schema`, `system`, `numerics`, `output`,
   `symmetry`, `basis` only), schema, then `numerics` with the threshold names
   allowed for a run with or without a basis, then `output` syntax and
   section object types.
2. `system` (geometry, charge, multiplicity), the keys of `symmetry`, then
   the molecule, as for [`mahoqc-system`](mahoqc-system.md#validation-order).
3. The form of `symmetry.subgroup`, the `symmetry_distance` value, then
   detection and projection (or [realization of `point_group`](symmetry.md#requested-point-group)),
   subgroup selection, species.
4. With a basis: `overlap_eigenvalue`, the basis section and data, the
   overlap matrix, its reduction, and the adaptation.
5. Writing `adapted_coefficients`, if it is a side-car.

<a id="output"></a>
## Output

`provenance.program` is `mahoqc-symmetry`. The top-level `thresholds` record
holds `symmetry_distance` and `symmetry_arithmetic` (effective tolerance and
arithmetic allowance in bohr; `null` for a single atom) and, with a basis,
`overlap_eigenvalue`. A forced fit can return a different distance from the
one echoed in `input.numerics.thresholds`. `results`:

| Member | Content |
| --- | --- |
| `symmetry` | Standalone catalogue, not the [SCF report](mahoqc-scf.md#symmetry-results); always with `enabled: true` and `geometry_used: "symmetrized"`: `detected_group`, `requested_group` (with `point_group`), `higher_symmetry_unresolved` (diagnostic), `center`, `axes`, `symmetrized_geometry`, `displacements`, `max_displacement`, `detected`, `working_group`, `working`, `selection` (`full` or `requested`), `species` (each member also with `matrices`, a complex `[degree, degree, order]` array in operation order; or a `rule` for continuous groups) |
| `symmetry.blocks` | With a basis: per species `species`, `dimension`, `copies`, `offset` |
| `symmetry.adapted_coefficients` | With a basis: the adapted orbital coefficients, real, `dimensionless`, shape `[ao_count, retained_count]`, inline up to the inline limit, otherwise the side-car `<prefix>.adapted_coefficients` |
| `basis` | With a basis: the basis record of [`mahoqc-integrals`](mahoqc-integrals.md#output) |
| `orthogonalization` | With a basis: `ao_count`, `retained_count`, `dropped_count`, `overlap_eigenvalues`, `cutoff` |

For methane (binary64) the result is `Td`, 24 operations, generators
`[1, 2, 6]`, five classes and species `R1.1`, `R1.2`, `R2.1`, `R3.1`, `R3.2`.
With `"basis": {"name": "sto-3g"}` the 9 spherical functions split into 3
copies of `R1.2` and 2 copies of `R3.2`.

<a id="warnings-errors-and-exit-status"></a>
## Warnings, errors and exit status

`Dropped <n> overlap modes` is the only warning (with a basis). Errors, with
exit status 1; only after subgroup form and distance checks does the message begin with
`Detected group: <group>; `. The name stays `undetermined` until ordinary
detection returns (before the separate projection) or, with `point_group`,
until realization returns. See [retry and combined errors](symmetry.md#requested-point-group).

| Condition | Kind | Location | Message (after the prefix) |
| --- | --- | --- | --- |
| `method`, `symmetry.enabled`, `symmetry.occupations`, or another unknown key | `invalid_input` | the key | `Unknown key "<key>"` |
| `overlap_eigenvalue` without a basis | `invalid_input` | `numerics.thresholds.overlap_eigenvalue` | `Unknown key "overlap_eigenvalue"` |
| Unavailable subgroup | `invalid_input` | `symmetry.subgroup` | `Unavailable subgroup embedding` |
| Incompatible charges or counts for `point_group` | `invalid_input` | `symmetry.point_group` | for example `Incompatible charges or counts: atoms 0 and 1 would both occupy the center` |
| No `point_group`: sites too close for the [detection tolerance](symmetry.md#detection-tolerance) | `invalid_input` | `system.geometry` | `Site separation atoms ...` |
| No `point_group`: insufficient arithmetic resolution for detection | `numerical_failure` | `null` | `Insufficient resolution: arithmetic allowance must be below t/4: ...` |
| No `point_group`: conflicting geometry fits | `invalid_input` | `system.geometry` | for example `Nonclosed site matches ...` |
| `basis.functions` is `both` | `invalid_input` | `basis.functions` | `Expected a single function kind` |
| Empty `basis.shells` | `invalid_input` | `basis` | `Invalid overlap reduction dimensions or cutoff` |
| Retained space not closed under the group, or [rounding](mahoqc-scf.md#nearly-dependent-bases) makes this uncertain | `invalid_input` | `basis` | `Cannot verify that the overlap cutoff respects the symmetry ...`, with the cutoff and rank |
| Unrecovered arithmetic loss, algebra or eigensolve failure | `numerical_failure` | `null` | |
| [Nearly dependent basis](mahoqc-scf.md#nearly-dependent-bases) | `numerical_failure` | `null` | for example `Retained orthogonality failure ...` |
| Missing or unwritable output directory even inline, or side-car [create/write/rename failure](outputs.md#side-car-files) | `io_failure` | `output.directory` | See [common errors](input-document.md#errors-common-to-all-executables) |
| Basis-set and side-car errors | | | As for [`mahoqc-integrals`](mahoqc-integrals.md#warnings-errors-and-exit-status) |

<a id="limits-per-scalar-type"></a>
## Limits per scalar type

Molecule checks apply but nuclear repulsion is not evaluated, so its
binary32 limit of 58 nuclei does not apply.

| Scalar type | Notes |
| --- | --- |
| All | Real adapted coefficients only; group orders are unbounded (for example $D_{31h}$ with 124 operations) |
| `binary32` | The default tolerance is about $10^{-4} L$; coordinates rounded more coarsely than that need `symmetry_distance` |
| `binary64`, `binary128`, `mpfr` | Tight defaults; rounded input coordinates generally need `symmetry_distance` |

<a id="examples"></a>
## Examples

Sample: [`sym-detect-methane`](../../samples/M000004/sym-detect-methane/README.md).
Regression cases with a basis: `sym-detect-octahedron` and
`sym-detect-icosahedron` under [`regressions/M000004/`](../../regressions/M000004/README.md).

<a id="point-group-detection-and-projection"></a>
## Point-group detection and projection

### Details

Candidate symmetry operations are tested on the whole molecule against the
distance tolerance; the accepted operations are closed into a group, named,
and given a convention frame. The geometry is then projected onto the nearest
geometry invariant under that fixed action (least total squared
displacement). A [group request](symmetry.md#requested-point-group) uses
that projection if the parent contains the action; otherwise a forced fit
can return different sites. A larger certified parent does not move them again.

### Derivation

- Nuclear point group [`SYM-EQ-001`](../formulation/symmetry/point-groups.md#sym-eq-001)
  and fixed-action projection [`SYM-EQ-002`](../formulation/symmetry/point-groups.md#sym-eq-002);
  reconstruction and lift in [`SYM-EQ-101`](../derivations/symmetry/point-groups.md#sym-eq-101)
  and [`SYM-EQ-102`](../derivations/symmetry/point-groups.md#sym-eq-102).
- Design: [`docs/design/symmetry.md`](../design/symmetry.md) (part A:
  lengths and uncertainty, candidates, requested geometry, names and axes,
  subgroup selection).

### Basis

- O. Beruski and L. N. Vidal (2014), DOI [`10.1002/jcc.23493`](https://doi.org/10.1002/jcc.23493)
  ([bibliography](../references/bibliography.md#beruski-vidal-2014)).
- Verification record: [`docs/verification/symmetry.md`](../verification/symmetry.md#implementation-record-part-a).

<a id="species-and-symmetry-adapted-basis"></a>
## Species and symmetry-adapted basis

### Details

Classes and characters are computed by class multiplication on the operation
list; representation matrices by projection of the regular action. With a
basis, shells are mapped by the group operations, the retained orbital basis
is projected onto each species and row, and the blocks are orthonormalized in
the overlap metric. The orthonormal vectors are [corrected](mahoqc-scf.md#nearly-dependent-bases) as in `mahoqc-scf`. Continuous groups use analytic rules
(`axial_frequency`, `harmonic_degree`) instead of finite lists.

### Derivation

- Classes and irreducibles [`SYM-EQ-003`](../formulation/symmetry/point-groups.md#sym-eq-003),
  normalization [`SYM-EQ-004`](../formulation/symmetry/point-groups.md#sym-eq-004),
  conjugate pairs [`SYM-EQ-005`](../formulation/symmetry/point-groups.md#sym-eq-005),
  shell actions [`SYM-EQ-006`](../formulation/symmetry/point-groups.md#sym-eq-006),
  matrix units [`SYM-EQ-007`](../formulation/symmetry/point-groups.md#sym-eq-007),
  linear generators [`SYM-EQ-008`](../formulation/symmetry/point-groups.md#sym-eq-008),
  retained action [`SYM-EQ-009`](../formulation/symmetry/point-groups.md#sym-eq-009),
  invariant operators [`SYM-EQ-010`](../formulation/symmetry/point-groups.md#sym-eq-010),
  adapted basis [`SYM-EQ-011`](../formulation/symmetry/point-groups.md#sym-eq-011);
  derived in [`SYM-EQ-103`](../derivations/symmetry/point-groups.md#sym-eq-103)
  to [`SYM-EQ-110`](../derivations/symmetry/point-groups.md#sym-eq-110).
- Overlap reduction shared with SCF: [`SCF-EQ-002`](../formulation/scf/hartree-fock.md#scf-eq-002),
  [`SCF-EQ-006`](../formulation/scf/hartree-fock.md#scf-eq-006); rounding errors of the actions
  [`SYM-EQ-111`](../derivations/symmetry/point-groups.md#sym-eq-111) to [`SYM-EQ-114`](../derivations/symmetry/point-groups.md#sym-eq-114);
  overlap integrals [`OVL-EQ-001`](../formulation/integrals/molecular-integrals.md#ovl-eq-001).
- Design: [`docs/design/symmetry.md`](../design/symmetry.md#clarified-in-implementation-m4-part-b)
  (part B) and its [limits for nearly dependent bases](../design/symmetry.md#metric-step).
- Symbolic verification: [`tools/symbolic/verify_symmetry.py`](../../tools/symbolic/verify_symmetry.py)
  (CTest `symmetry-symbolic`).

### Basis

- J. D. Dixon (1967), DOI [`10.1007/bf02162877`](https://doi.org/10.1007/bf02162877)
  ([bibliography](../references/bibliography.md#dixon-1967)).
- J.-P. Serre (1977), DOI [`10.1007/978-1-4684-9458-7`](https://doi.org/10.1007/978-1-4684-9458-7)
  ([bibliography](../references/bibliography.md#serre-1977)).
- Verification record: [`docs/verification/symmetry.md`](../verification/symmetry.md#implementation-record-part-b).
