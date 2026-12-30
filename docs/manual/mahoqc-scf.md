# `mahoqc-scf`

Verified at M10

`mahoqc-scf` solves the Hartree–Fock equations for a molecule in a Gaussian
basis: restricted closed-shell (RHF), unrestricted (UHF) and restricted
open-shell (ROHF), with DIIS acceleration, the core-Hamiltonian guess or a
restart from a previous output, and point-group symmetry. It is the
executable of the `scf` module, added in milestone M3 and extended with
symmetry in milestone M4 (part C).

Design: [`docs/design/scf.md`](../design/scf.md) and, for symmetry,
[`docs/design/symmetry.md`](../design/symmetry.md#c-scf-contract).
Source: [`apps/scf/main.cpp`](../../apps/scf/main.cpp) and the SCF driver
that it shares with [`mahoqc-scf-gradient`](mahoqc-scf-gradient.md) since
M5 part B, [`mahoqc-optimize`](mahoqc-optimize.md) since M5 part C,
[`mahoqc-frequencies`](mahoqc-frequencies.md) since M5 part D,
[`mahoqc-mp2`](mahoqc-mp2.md) since M6 part D,
[`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md) since M10 part D,
[`mahoqc-ci`](mahoqc-ci.md) since M7 part F,
[`mahoqc-cc`](mahoqc-cc.md) since M9 part F and
[`mahoqc-cc-gradient`](mahoqc-cc-gradient.md) since M11 part E
(`method.correlation`, the `cc`, `cc_gradient`, `ci`, `mp2`, `mp2_gradient` and `frequencies` sections, `mp2_response`, `finite_difference_step`, the `optimization`
section and the force and displacement thresholds of
`mahoqc-optimize` are refused here as unknown keys): [`apps/common/scf_driver.hpp`](../../apps/common/scf_driver.hpp),
[`apps/common/scf_calculate.hpp`](../../apps/common/scf_calculate.hpp),
[`apps/common/scf_symmetry.hpp`](../../apps/common/scf_symmetry.hpp) and
[`apps/common/scf_symmetry_restart.hpp`](../../apps/common/scf_symmetry_restart.hpp)
(formerly `apps/scf/calculate.hpp`, `symmetry.hpp` and `symmetry_restart.hpp`;
the move did not change the behaviour of `mahoqc-scf`,
[clarification B13](../design/gradients.md#part-b-clarifications)).

<a id="usage"></a>
## Usage

```bash
mahoqc-scf input.json > result.json
```

Coefficient and density matrices are always written to side-car files in
`output.directory`; keep `result.json` together with them. A complete worked
example is on the [Getting started](getting-started.md) page.

<a id="input"></a>
## Input

Every key `mahoqc-scf` accepts:

| Key | Type | Default | Allowed values and notes |
| --- | --- | --- | --- |
| `schema.name`, `schema.version` | string, integer | required | `mahoqc-input`, `2` |
| `system.geometry` (`unit`, `atoms` with `element` and `position`, or `file`) | object | required | As on the [input document](input-document.md#geometry) page |
| `system.charge`, `system.multiplicity` | integer | required | RHF requires multiplicity 1 |
| `method.name` | string | required | `rhf`, `uhf`, `rohf` |
| `method.max_iterations` | integer | 200 | At least 2; counts evaluations of the physical Fock operator(s) |
| `method.guess` | object | `{"kind": "core"}` | [Guess and restart](#guess-and-restart) |
| `method.guess.kind` | string | required if object present | `core` (no selectors) or `restart` (exactly one selector) |
| `method.guess.file` | string | | With `restart`: a previous successful `mahoqc-scf` output, absolute or relative to the input directory |
| `method.guess.record` | object | | With `restart`: the restart record (requires archived files) that an output echoes; exactly one of `file` and `record` |
| `basis.name` | string | one of `name`, `shells` is required | A basis-set name, as for [`mahoqc-integrals`](mahoqc-integrals.md#the-basis-section) |
| `basis.shells` | array | one of `name`, `shells` is required | Inline shells with `atom`, `angular_momentum`, `exponents`, `coefficients`, as for [`mahoqc-integrals`](mahoqc-integrals.md#the-basis-section) |
| `basis.functions` | string | `spherical` | `cartesian` or `spherical`; `both` is refused |
| `symmetry.enabled` | Boolean | `true` | `false` uses the original geometry and an unblocked solve |
| `symmetry.point_group` | string | absent | Request invariance under a group and project the geometry onto it ([Symmetry](symmetry.md#requested-point-group)) |
| `symmetry.subgroup` | string or object | absent | Work in a subgroup of the detected group: a name (`C1`, `Cs`, `Ci`, `C2`, `C2v`, `C2h`, `D2`, `D2h`) or an object `{"generators": [i, ...]}` with the single key `generators` ([Symmetry](symmetry.md#subgroup-selection)) |
| `symmetry.occupations` | array | absent (aufbau) | Fixed counts per species: objects with `species`, `alpha`, `beta` ([Symmetry](symmetry.md#fixed-occupations)) |
| `numerics.scalar_type` | string | required | `binary32`, `binary64`, `binary128`, `mpfr` (as built) |
| `numerics.precision_bits` | integer | 256 | `mpfr` only; 256 to 65536 inclusive |
| `numerics.threads` | integer | 1 | [BLAS thread request and limits](input-document.md#numerics) |
| `numerics.thresholds.overlap_eigenvalue` | real | $64e$ | Overlap eigenvalues below it are dropped (dimensionless) |
| `numerics.thresholds.energy_change` | real | $16e^{4/5}$ | Absolute change of the total energy between iterations, hartree |
| `numerics.thresholds.orbital_gradient` | real | $8e^{3/4}$ | Largest absolute entry of the orbital residual, hartree |
| `numerics.thresholds.symmetry_distance` | real | $16e^{3/4}L$ | Geometric tolerance of symmetry detection, bohr ([Symmetry](symmetry.md#detection-tolerance)) |
| `output.directory`, `output.prefix`, `output.inline_limit` | string, string, integer | `.`, plain input stem (none on stdin), 1024 | As on the [input document](input-document.md#output) page; coefficients and densities are side-cars whatever the inline limit |

Here $e = 2^{1-p}$ is the spacing of the working type at one ($p$ the precision
in bits) and $L$ the radius of the centered molecule. Every threshold must be a
positive finite real. The three SCF thresholds (and `symmetry_distance` when
given) are echoed in `input.numerics.thresholds`; all effective values are in
the top-level `thresholds`. Defaults
([`scf.md`](../design/scf.md#thresholds)):

| Type ($p$) | `overlap_eigenvalue` | `energy_change` (hartree) | `orbital_gradient` (hartree) |
| --- | ---: | ---: | ---: |
| `binary32` (24) | 7.63e-6 | 4.63e-5 | 5.13e-5 |
| `binary64` (53) | 1.42e-14 | 4.80e-12 | 1.46e-11 |
| `binary128` (113) | 1.23e-32 | 1.71e-26 | 4.14e-25 |
| `mpfr` (256) | 1.11e-75 | 6.22e-61 | 2.14e-57 |
| `mpfr` (512) | 9.55e-153 | 1.39e-122 | 3.41e-115 |

A minimal input ([`samples/M000003/scf-rhf-water-sto3g`](../../samples/M000003/scf-rhf-water-sto3g/README.md)
uses the same with symmetry off):

```json
{
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"geometry": {"file": "water.xyz"}, "charge": 0, "multiplicity": 1},
  "basis": {"name": "sto-3g"},
  "method": {"name": "rhf"},
  "numerics": {"scalar_type": "binary64"}
}
```

<a id="guess-and-restart"></a>
### Guess and restart

Omit `method.guess` for core. A present object requires `kind`: `{}` fails
at `method.guess.kind`. Core forbids `file` and `record`; restart requires
exactly one (`invalid_input` at `method.guess` for both or neither; with core
a selector is an unknown key at its own path).

`{"kind": "core"}` starts from the eigenvectors of the core Hamiltonian in the
retained orthogonal basis. Unblocked UHF shares these eigenvectors between
spins, so equal counts give identical initial occupied spaces. In exact
arithmetic the spaces stay equal if equal operators always lead to the same
occupied-space selection. With symmetry enabled, [fixed occupations](symmetry.md#fixed-occupations)
can select different spaces for alpha and beta even at equal totals
([`SYM-EQ-012`](../formulation/symmetry/point-groups.md#sym-eq-012)).
A common core operator alone guarantees neither a restricted solution nor a
spin eigenstate, and the guess need not find the lowest-energy solution.

<a id="higher-state"></a>
**A higher state after a small displacement.** The start from the core Hamiltonian is made anew at every geometry, and which
orbitals it fills can change from one geometry to the next. An example is OH with UHF in 6-31G: the [minimal input](#input) with this geometry in bohr, multiplicity 2, `method.name` `uhf`,
`basis.name` `6-31g`, `binary64` and symmetry off: O at (0, 0.125, 0), H at (0.3125, 0, $z$).

| $z$ | Start | Total energy (hartree) |
| ---: | --- | ---: |
| 1.875 | core | -75.3617298 |
| 1.845 | core | **-75.2091126** |
| 1.845 | core, with `symmetry` as below | -75.3625987 |

Here $z$ is a coordinate, not the bond length. After a displacement of 0.03 bohr the program converges 0.153 hartree higher, with the hole in a $\sigma$ instead of a $\pi$ orbital.
There is no warning. Symmetry on without further keys gives the same two energies; only the occupations in the output differ then. Convergence means that the determinant is stationary to the thresholds;
it is no statement about which state it is. What helps:

- *Compare the Hartree–Fock energies* of neighboring geometries. A small displacement changes the energy of one state little, so that a jump is a sign of another state. It is no proof, and a smooth curve is none either: compare the occupations and, for UHF, $\langle S^2\rangle$ too.
- *Give the occupations* of the wanted state. Run the point with the lower energy again with symmetry on and the subgroup that both points have; with symmetry off
  `results.symmetry.occupations` is `null`. Copy its counts into the input of the other point, here:
  `"symmetry": {"subgroup": "C2v", "occupations": [{"species": "R1.2", "alpha": 1, "beta": 1}, {"species": "R1.3", "alpha": 1, "beta": 0}, {"species": "R1.4", "alpha": 3, "beta": 3}]}`
  ([Symmetry](symmetry.md#fixed-occupations)).
- *Start from the orbitals of the neighboring geometry.* [`mahoqc-optimize`](mahoqc-optimize.md) and [`mahoqc-frequencies`](mahoqc-frequencies.md) do this by themselves
  from their second point on. It helps to follow a state but does not guarantee it. `mahoqc-scf` cannot: a restart needs [the same positions](#guess-and-restart).

So the final energy of an optimization can be lower than that of a new `mahoqc-scf` run at the same final geometry. The optimization of OH from $z=1.875$ ends at
-75.3631775 hartree, and `mahoqc-scf` from the core Hamiltonian at its `final_geometry` gives -75.2077749 ([record](../verification/scf.md#diis-higher-state)).
Another scalar type or another version of the program can also lead to another state from the same input, above all for stretched bonds and open shells, since the first steps
differ by rounding: compare the energies and occupations after such a change too.

`{"kind": "restart", "file": "previous.json"}` starts from the final occupied
orbitals of a successful version-3 `mahoqc-scf` output. An output of
[`mahoqc-scf-gradient`](mahoqc-scf-gradient.md#guess-and-restart) is refused
(`Restart source is not a successful version-3 mahoqc-scf document`); the
converse restart is accepted. The source must have
an inline geometry (an output always has), and its side-cars must be in its
own `output.directory` relative to the source file. The restart requires the
same method, spin counts, atoms and positions, basis (including inline shell
values and the data digest), scalar type and precision, and, with symmetry
enabled, the same constants set and symmetry context; iteration controls may change.
There is no basis projection or type conversion. The occupied columns are
checked for orthonormality and for lying in the retained span (both to
$8\sqrt{e}$); they are never repaired.

On success the starting coefficient side-cars are copied into this run's
output directory as `<prefix>.guess_coefficients_spatial` (RHF, ROHF) or
`<prefix>.guess_coefficients_alpha` and `<prefix>.guess_coefficients_beta`
(UHF), and the echo becomes `{"kind": "restart", "record": {...}}`. The
record needs these files. See [SCF design](../design/scf.md#restart-proposed-field-choices)
and [symmetry design](../design/symmetry.md#restart-and-failure-paths).

<a id="restart-archive"></a>
#### Restart archive shared by the SCF family

For `file`, SCF, MP2, CI and CC accept only SCF; gradient, optimization and frequencies
accept SCF or SCF-gradient. No program accepts an MP2, CI or CC output as a restart. Supply a
successful version-3 output, not an input or a bare archive. The loader
uses the source's echoed **original** inline geometry, not the projected
result. It does not follow an old XYZ path. For either selector, loading
and occupied-guess errors (`invalid_input` for incompatible or corrupt data,
`io_failure` for unreadable files) report **`method.guess.file` or
`method.guess.record`**, even for a bad nested position key. These checks
follow initial rank reduction; they are distinct from selector syntax.

| Record part | Parent or object | Members |
| --- | --- | --- |
| `method.guess.record` | `method.guess` | `method`, `symmetry`, `atoms`, `n_alpha`, `n_beta`, `scalar_type`, `basis`, `inline_shells`, `orbitals` |
| `method.guess.record.atoms[i]` | `atoms` | `atomic_number`, `position` |
| `method.guess.record.atoms[i].position` | `position` | `unit`, `shape`, `values` and the optional `complex` of an inline quantity, in bohr; a side-car description (`file`, `element_type`, `precision_bits`, `byte_order`, `symmetry`, `sha256`) is refused |
| `method.guess.record.orbitals.<spin>` | `orbitals.<spin>` | `occupations`, `coefficients` (`<spin>` is `spatial`, or `alpha` and `beta`) |
| `method.guess.record.orbitals.<spin>.coefficients` | `coefficients` | `unit`, `shape`, `file`, `element_type`, `precision_bits`, `complex`, `byte_order`, `symmetry`, `sha256` (a side-car description); the inline form with `values` is refused |
| `method.guess.record.symmetry` | `results.symmetry` as source | Off: only `{"enabled":false}`. Enabled: the [source report](#symmetry-results) **plus** the context below |

`method` is the method name string; `n_alpha`, `n_beta` are integer counts.
Match these and the [scalar record](outputs.md#provenance) exactly. `atoms`
is an ordered array: integer atomic numbers and real positions of shape `[3]`
must agree exactly at working precision. `basis` matches the result basis
object including function kind, original name **spelling** and digest (also
checked against source provenance). `inline_shells` is null for named bases,
otherwise an ordered shell array with matching atom and angular momentum
and equal exponents and coefficients at working precision.

For each block, integer occupations must be closed then open then empty
(2/1/0 spatial, 1/0 per UHF spin). Their length is the positive source rank
(from source orthogonalization or inferred from the first archived block),
at least `n_alpha` and at most the AO count. Real dimensionless
[coefficient files](outputs.md#side-car-files) have shape `[ao_count, rank]`,
`complex:false`, binary `byte_order` or MPFR `precision_bits`, and verified
checksums. Only occupied columns seed the solve. With symmetry off, source
and current ranks need not coincide if the occupied checks pass.

| Extra enabled symmetry member | Type and comparison |
| --- | --- |
| `controls` | Echoed symmetry object including fixed counts when supplied; fixed counts must agree with occupied labels and cannot inherit descent |
| `distance_override`, `symmetry_distance` | Input override (null if absent) and effective distance (null for one atom), reals in bohr when present |
| `constants_set`, `cutoff`, `retained_count` | String, dimensionless real overlap cutoff and integer rank; the current rank must match |
| `labels` | Object keyed by `spatial` or `alpha` and `beta`; arrays for **occupied columns only**, each label a `species` string and zero-based integer `copy` and `row` |

Discrete metadata, including the catalogue and descent event, must match;
a valid automatic descent is reconstructed and marked inherited. Scalar
settings compare at working precision. Derived sites and displacement use
a geometry error allowance; frames and characters use dimension- and
group-dependent [restart tolerances](../../apps/common/scf_symmetry_restart.hpp),
not text equality.

With symmetry enabled, each occupied label must name a valid species and
copy. Within each block every occupied copy must contain each in-range row
exactly once, all in one occupation class (never split between ROHF closed
and open). Each copy must lie in its declared species. Its projector and
each spin's occupied projector must be invariant under the working group;
requested fixed counts must also hold. Rotations and permutations within a
complete copy are allowed: individual eigenvectors need not match. Arbitrary
mixing of occupied columns can fail these [species and projector checks](../design/symmetry.md#restart-and-failure-paths)
even when it preserves orthonormality and the total occupied space.

For example, `old/result.json` with echoed directory `matrices` reads source
coefficients in `old/matrices/`. A new `job/input.json` with selector
`../old/result.json` and directory `copies` writes the archive in
`job/copies/`. Save its echoed `input` as `job/replay.json` with a fresh
prefix: `record` resolves files against the **current** input directory
plus `copies`. Do not put the replay in `job/copies/` and keep `copies`
as the directory. Keep the archived files, not just the JSON.
See [replay](../design/scf.md#replay-from-the-new-output). The
[restart sample](../../samples/M000003/scf-rhf-water-restart/README.md) shows
the commands.

<a id="validation-order"></a>
### Validation order

1. The common envelope: JSON, top-level keys, schema, `numerics` (including
   allowed threshold names), `output` syntax, section object types.
2. `system` and the molecule, as for [`mahoqc-system`](mahoqc-system.md#validation-order).
3. `method.name`, the method keys, `max_iterations`, `guess`, threshold
   values; then RHF requires a singlet.
4. Symmetry controls and distance, detection and projection (or
   [requested group realization](symmetry.md#requested-point-group)), then
   subgroup selection. Off mode warns and continues after a detection or
   projection failure, not after invalid controls or thresholds.
5. Nuclear repulsion (including the [58-nucleus binary32 guard](mahoqc-system.md#limits-per-scalar-type)), then `basis` (required, one function kind) and the integrals, as for
   [`mahoqc-integrals`](mahoqc-integrals.md#validation-order).
6. Empty `basis.shells` is not cutoff loss: for neutral He RHF here and in
   gradient, optimization and frequencies, `Invalid RHF problem or options`
   (`invalid_input`, null location) precedes reduction. Neutral singlet He
   with UHF or ROHF likewise names `UHF` or `ROHF` in that message. For nonempty inputs,
   [positive contraction norms](mahoqc-integrals.md#the-basis-section) are
   required. Overlap reduction: a materially negative eigenvalue, or vectors that are not
   orthonormal [before or after their correction](#nearly-dependent-bases), is a
   `numerical_failure`; zero retained rank or $N_{\alpha}$ above the rank is
   `invalid_input` at `basis`.
7. Symmetry adaptation and fixed occupations; restart checks.
8. The iterations; nonconvergence.
9. [Publication](outputs.md#side-car-files): restart copies if any, then
   coefficients and densities. Use a fresh prefix to avoid replacing earlier files.

<a id="output"></a>
## Output

`provenance.program` is `mahoqc-scf`. The top-level `thresholds` record holds
`overlap_eigenvalue`, `energy_change`, `orbital_gradient`, and
`symmetry_distance` and `symmetry_arithmetic` (unlike the optional input
override, these give the [effective tolerance](symmetry.md#detection-tolerance)
and arithmetic allowance in bohr, `null` for a single atom or when unavailable). `results`, in this order:

| Member | Content |
| --- | --- |
| `symmetry` | Detected and working groups, geometry used, species, blocks, occupations ([below](#symmetry-results)) |
| `energy` | `total`, `one_electron`, `two_electron`, `nuclear_repulsion`, each a quantity in `hartree` |
| `orbitals` | `spatial` (RHF, ROHF) or `alpha` and `beta` (UHF); each with `energies` (inline, `hartree`, shape `[retained_count]`), `occupations` (integers per column: 0/2 for RHF, 0/1 for UHF, 0/1/2 for ROHF), `labels` (per column `species`, `copy`, `row`; `null` with symmetry off) and `coefficients` (side-car, `dimensionless`, shape `[ao_count, retained_count]`). ROHF adds `orbital_energy_convention`: `roothaan_1960` |
| `densities` | `total`, and for UHF and ROHF also `alpha` and `beta`: side-cars, `dimensionless`, shape `[ao_count, ao_count]` |
| `spin_squared` | UHF and ROHF only: $\langle \hat S^2 \rangle$ of the determinant, `dimensionless` |
| `electron_counts` | `n_alpha`, `n_beta` |
| `iterations` | One row per evaluation: `iteration`, `total_energy`, `energy_change` (current minus previous; `null` in row 1), `max_residual` (`hartree`), `diis_vectors`, `diis_evicted`, `diis_pruned` |
| `orthogonalization` | `ao_count`, `retained_count`, `dropped_count`, `overlap_eigenvalues` (ascending, inline), `cutoff` |
| `basis` | The basis record of [`mahoqc-integrals`](mahoqc-integrals.md#output) for the selected kind |

Columns are ordered closed, then open, then virtual, and within a class by
orbital energy. The orbitals of each class are the eigenvectors of the
physical Fock operator within that class of the converged determinant;
orbital energies of ROHF follow the Roothaan (1960) coupling operator. The
side-car quantity names are `coefficients_spatial`, `coefficients_alpha`,
`coefficients_beta`, `density_total`, `density_alpha`, `density_beta`, and
for a restart also the `guess_coefficients_*` copies. The AO row index varies
fastest. The total density is $P^{\alpha} + P^{\beta}$ in the AO basis.

<a id="symmetry-results"></a>
### `results.symmetry`

This table also describes the CI, MP2, CC and gradient reports, optimization's starting
report and frequency `results.reference.symmetry`, not the standalone
[symmetry output](mahoqc-symmetry.md#output). With symmetry off, `working_group`,
`working` and `occupations` are null; `working_axes`, `species` and `blocks`
are absent. If off-mode detection or projection fails, `center`, `axes`,
`symmetrized_geometry`, `displacements`, `max_displacement` and `detected`
are absent too. Orbital `labels` are null when off, otherwise per column.

| Member | Content |
| --- | --- |
| `detected_group` | Returned parent (`C2v`, `Td`, `Dinfh`, `O(3)`, ...), not necessarily maximal after a [forced fit](symmetry.md#requested-point-group), or `undetermined` |
| `requested_group` | Only with `symmetry.point_group`: the requested name |
| `higher_symmetry_unresolved` | Diagnostic, only when higher symmetry of a projected geometry could not be certified |
| `enabled` | Whether the projected geometry and blocking were used |
| `geometry_used` | `symmetrized` or `original` |
| `center`, `axes` | Center in bohr (shape `[3]`) and the convention frame (`dimensionless`, `[3, 3]`, columns $x, y, z$ in input coordinates) |
| `symmetrized_geometry` | The projected geometry, inline, in bohr, atoms in input order |
| `displacements`, `max_displacement` | Projected minus input positions, bohr, shape `[3, atom_count]`, and the largest |
| `detected` | The parent group: `operations` (each `matrix`, `[3, 3]`, and `permutation`, target atom per source atom), `generators`, `classes`; or `continuous` (`axial` with `axis`, `mirror_normal`, `reversal`; or `orthogonal`) |
| `working_group`, `working`, `working_axes` | Name, descriptor and frame of the group used; `null` (and no `working_axes`) with symmetry off |
| `selection` | `full`, `requested` (subgroup), `partial_aufbau` (automatic descent) or `off` |
| `descent` | Only after an automatic descent: `from_group`, `to_group`, `stage` (`core` or `trial`), `step`, `spin`, `species`, `remaining`, `reason` (`partial_multiplet`), `source_catalogue` (`working`, `axes`, `species` before descent); `inherited: true` when carried over by a restart |
| `species` | The species of the working group with `dimension` and `members` (`label`, `degree`, `characters`), or a continuous `rule` (`axial_frequency` or `harmonic_degree`) |
| `blocks` | Per block `species`, `dimension`, `copies`, `offset` |
| `constrained` | `true` when symmetry is enabled and the working group is not `C1` |
| `occupations` | Actual counts per species (`species`, `alpha`, `beta`); `null` with symmetry off |

The meaning of species labels and how to choose occupations are explained on
the [Symmetry](symmetry.md) page.

<a id="warnings-errors-and-exit-status"></a>
## Warnings, errors and exit status

Warnings in append order (see [error persistence](outputs.md#error-documents)):

| Warning | When |
| --- | --- |
| `Symmetry detection failed: <reason>` | Off-mode detection or projection failed; the run continues on the original sites |
| `Constrained SCF excludes spatially broken branches; stability was not tested` | Symmetry enabled with a working group other than `C1` |
| `Partial multiplet: symmetry descent to <group>` | Aufbau would split a degenerate set; the run continued in a subgroup |
| `Alternative whole-copy occupations at an energy tie` | Aufbau found more than one admissible filling of tied levels |
| `Dropped <n> overlap modes` | Overlap eigenvalues below `overlap_eigenvalue` were removed |

Errors (exit status 1, no results, no promised side-cars). Once the molecule
has been validated, every message begins with `Detected group: <group>; `,
where `<group>` stays `undetermined` until detection **and** projection
succeed (also when disabled), or until [requested group realization](symmetry.md#requested-point-group)
returns. A provisional detection inside realization does not set the name;
if both attempts fail, the realization kind and location apply.
Observed and specified errors besides those of
[`mahoqc-integrals`](mahoqc-integrals.md#warnings-errors-and-exit-status):

| Condition | Kind | Location | Message (after the prefix) |
| --- | --- | --- | --- |
| No `method` | `invalid_input` | `method` | `mahoqc-scf requires method` |
| Unknown method | `invalid_input` | `method.name` | `Unknown SCF method` |
| Unknown method key | `invalid_input` | `method.<key>` | `Unknown key "<key>"` |
| `max_iterations` below 2 | `invalid_input` | `method.max_iterations` | `Expected at least 2` |
| Unknown guess kind | `invalid_input` | `method.guess.kind` | `Unknown SCF guess kind` |
| Restart without exactly one of `file`, `record` | `invalid_input` | `method.guess` | `Specify exactly one restart file or record` |
| Threshold not positive and finite | `invalid_input` | `numerics.thresholds.<name>` | `Threshold must be positive and finite` |
| RHF with multiplicity other than 1 | `invalid_input` | `system.multiplicity` | `RHF requires a singlet` |
| Symmetry controls with `enabled: false` | `invalid_input` | `symmetry.<key>` | `Cannot request symmetry controls when disabled` |
| Enabled without `point_group`: sites too close for the [detection tolerance](symmetry.md#detection-tolerance) | `invalid_input` | `system.geometry` | `Site separation atoms ...` |
| Enabled without `point_group`: conflicting fits | `invalid_input` | `system.geometry` | varies with the conflict |
| Enabled without `point_group`: insufficient arithmetic resolution | `numerical_failure` | `null` | `Insufficient resolution: arithmetic allowance must be below t/4: ...` |
| No `basis` | `invalid_input` | `basis` | `mahoqc-scf requires basis` |
| `functions: both` | `invalid_input` | `basis.functions` | `SCF requires a single function kind` |
| Nonempty basis with zero retained rank or $N_{\alpha}$ above the rank | `invalid_input` | `basis` | with rank and required count |
| Materially negative overlap eigenvalue, overlap eigensolver breakdown | `numerical_failure` | `null` | |
| [Nearly dependent basis](#nearly-dependent-bases): the orthonormal vectors or a symmetry test miss their limit | `numerical_failure` | `null` | see there |
| Restart source or coefficient copy unreadable | `io_failure` | `method.guess.file` or `method.guess.record` | `Not a readable regular file: <path>` |
| Restart incompatible (method, spins, scalar context, basis, atoms, symmetry) or corrupt (checksum, shape, occupations, metric) | `invalid_input` | `method.guess.file` or `method.guess.record` | for example `Restart method, spin counts or scalar context do not match` |
| Restart [copy, row or subspace checks](#restart-archive) fail | `invalid_input` | `method.guess.file` or `method.guess.record` | `Invalid occupied symmetry labels` or `Starting orbitals violate species or projector invariance` |
| Fixed occupations invalid | `invalid_input` | `symmetry.occupations[i].species`, `.alpha`, `.beta`, or `symmetry.occupations` | for example `Count splits a multiplet; select a subgroup or disable symmetry` |
| Unavailable subgroup | `invalid_input` | `symmetry.subgroup` | `Unavailable subgroup embedding` |
| Nonfinite physical quantity or failed required orbital solve (not the [DIIS bordered solve](#diis-acceleration)) | `numerical_failure` | `null` | stage; iteration where applicable |
| Iteration cap reached | `not_converged` | `null` | `SCF did not converge after <n> iterations: energy change <dE> hartree, residual <r> hartree` |
| [Side-car creation, write or rename failed](outputs.md#side-car-files), including a missing or unwritable directory | `io_failure` | `output.directory` | See [publication messages](outputs.md#side-car-files) |

For an odd electron count a singlet already fails the parity rule of
`system`; a valid odd-electron doublet passes `system` and fails the RHF rule.

<a id="limits-per-scalar-type"></a>
## Limits per scalar type

| Scalar type | Notes |
| --- | --- |
| All | Real orbitals only; full $K^4$ ERI tensor in memory; no level shift, damping, fractional occupation, stability analysis or second-order SCF. A converged result is a stationary point, not a certified minimum. At a degeneracy across occupation classes the selected determinant may depend on the eigensolver |
| `binary32` | Converges to the default thresholds above (about $5 \times 10^{-5}$ hartree); total energies agree with binary64 to better than $5 \times 10^{-7}$ relative (up to $4 \times 10^{-5}$ hartree) on the M3 regression cases ([cross-type comparison](../verification/scf.md#cross-type-comparison)) |
| `binary64` | The production type |
| `binary128`, `mpfr` | Tight defaults need more iterations: RHF water/cc-pVDZ took 9, 17, 29 and 54 iterations in `binary32`, `binary64`, `binary128` and `mpfr` (256 bits) ([Precision](precision.md#cost)) |

<a id="examples"></a>
## Examples

Samples, under [`samples/M000003/`](../../samples/M000003/README.md) and
[`samples/M000004/`](../../samples/M000004/README.md):

| Sample | Shows |
| --- | --- |
| [`scf-rhf-water-sto3g`](../../samples/M000003/scf-rhf-water-sto3g/README.md) | RHF, symmetry off |
| [`scf-uhf-oh-sto3g`](../../samples/M000003/scf-uhf-oh-sto3g/README.md) | UHF doublet, `spin_squared` |
| [`scf-rohf-li-sto3g`](../../samples/M000003/scf-rohf-li-sto3g/README.md) | ROHF doublet |
| [`scf-rhf-water-restart`](../../samples/M000003/scf-rhf-water-restart/README.md) | Restart from a file and replay of the echoed record |
| [`sym-rhf-ammonia`](../../samples/M000004/sym-rhf-ammonia/README.md) | Symmetry-constrained RHF in $C_{3v}$ with a `symmetry_distance` override |
| [`sym-rohf-oxygen-counts`](../../samples/M000004/sym-rohf-oxygen-counts/README.md) | ROHF triplet O2 with fixed species occupations |
| [`sym-uhf-oh-off`](../../samples/M000004/sym-uhf-oh-off/README.md) | UHF with symmetry disabled |

Results of these samples in a binary64 Release build at this revision:
water RHF/STO-3G $-74.9633191228515$ hartree in 9 iterations (symmetry off;
$C_{2v}$ detected); OH UHF/STO-3G $-74.36350668859399$ hartree,
$\langle S^2 \rangle = 0.7534543$; Li ROHF/STO-3G $-7.315526005555428$ hartree,
$\langle S^2 \rangle = 0.75$; ammonia RHF $-55.45419137887224$ hartree in
$C_{3v}$; O2 ROHF $-147.63214176942043$ hartree in $D_{\infty h}$. These are
illustrations, not reference values.

Regression cases: [`regressions/M000003/`](../../regressions/M000003/README.md)
(RHF, UHF and ROHF on H2, water, OH and Li, and six expected-error cases) and
[`regressions/M000004/`](../../regressions/M000004/README.md) (symmetry-enabled
RHF, UHF and ROHF, descent, fixed counts, and the expected error
`sym-rohf-oh-partial`).

<a id="restricted-and-unrestricted-hartreefock"></a>
## Restricted and unrestricted Hartree–Fock

### Details

The AO overlap is reduced by canonical orthogonalization: eigenvectors with
eigenvalue at or above `overlap_eigenvalue` are kept, smaller ones dropped
with a warning. The Fock matrices are built from the AO integrals by direct
contraction of the full ERI tensor. RHF solves the Roothaan–Hall equations,
UHF the Pople–Nesbet equations with one coefficient set per spin. Iteration 1
evaluates the guess; from iteration 2 the run stops when both the absolute
energy change and the largest residual entry are below their thresholds. The
residual is the commutator of Fock and density in the orthogonal basis.

<a id="nearly-dependent-bases"></a>
**Nearly dependent bases.** Small eigenvalues of the overlap matrix magnify rounding errors. The orthonormal vectors are
therefore corrected once, or twice if needed, with a product that carries its rounding errors along, with symmetry on and off. The
span, the retained number and `overlap_eigenvalues` do not depend on this. Then they must be orthonormal within
$\tau=\max(32Ke/(1-Ke),\ 8e\,c^{1/2})$ (Frobenius norm of the defect), with $K$ the number of functions, $e$ the spacing at one of the type and $c$ the ratio of the largest to the
smallest retained overlap eigenvalue. With symmetry on, four tests of the symmetry in these vectors, and a fifth in `mahoqc-mp2`, allow $e\,c$ where that is more than their usual limit.
Both are rules for refusing, not error bounds: a run that passes can still have lost digits, because the rounding of the integrals is magnified as well, by about $c$ and for some excited CI roots [by more](../verification/scf.md#metric-higher-roots), and
a correct one can be refused. The [regression cases](../verification/scf.md#metric-cases) of the step are examples. The messages, `numerical_failure` except the last:

| Message contains | Meaning |
| --- | --- |
| `overlap reduction: metric loss`, without further text | An element of the defect exceeds $8e^{1/2}$ **before** the correction |
| `overlap reduction: metric loss after the correction` | The corrected vectors miss $\tau$; with defect and limit |
| `overlap reduction: the retained overlap is too ill-conditioned for a metric test in this scalar type` | $\tau$ would be 1/4 or more |
| `The retained overlap is too ill-conditioned for the symmetry tests in this scalar type` | $e\,c$ would be 1/4 or more; symmetry on |
| `Retained orthogonality failure`, `Retained generator metric failure`, `forbidden symmetry blocks`, `Partner transfer failure`, `Species closure failure`, `occupied spin projector violates symmetry` | A symmetry test misses its limit; with defect and limit, except the last |
| `Invalid retained metric`, `Adapted metric failure`, `Adapted retained metric failure` | The vectors, the adapted orbitals or the transform between them are not orthonormal within their limit; with defect and limit; symmetry on |
| `Full-rank action lost numerical closure` | With no function dropped, the transformed vectors cannot be reconstructed within a limit that contains $\tau$. This is loss of digits, not a split by the cutoff; with defect and limit; symmetry on |
| `AO metric is not invariant`, `AO generator metric failure` | The overlap matrix itself is not invariant within its limit; with defect and limit; symmetry on |
| `linalg: orthonormalize: nonfinite Gram matrix` | The defect of the vectors is not a finite number |
| `lifted orbital metric loss` | The final orbitals miss $\tau$; symmetry on |
| `Cannot verify that the overlap cutoff respects the symmetry` (`invalid_input` at `basis`) | `overlap_eigenvalue` separates functions that the group connects, or rounding errors are too large to tell, mostly if $c$ is large; symmetry on |

What can help: a larger `overlap_eigenvalue`, for example $10^{-6}$ to $10^{-4}$, or a less diffuse basis. A larger value acts only if it exceeds some
`overlap_eigenvalues`: `retained_count` must then be smaller. The calculation has another basis after that. Compare occupations and energies for two or three values,
since the SCF can also end in another solution or not converge, and no direction of the change is guaranteed, least of all for correlation energies.
Excited states, and all states that occupy an orbital with a large part of a weak mode (a small retained overlap eigenvalue), lose the most digits. No message says so: in [one example](../verification/scf.md#metric-higher-roots) with
$c=1.2\cdot10^4$ the lowest CI root in `binary64` is wrong by 7e-11 hartree and excited roots by up to 1.3e-9. Compare such results with a wider scalar type; agreement of symmetry on and off does not show the loss.
A wider scalar type lowers $e\,c$ and the loss of digits, but defect and limit shrink together, so that a test can fail there as well.
`symmetry.enabled` false avoids the symmetry tests, but not the loss of digits. This is the way for small symmetric systems
with several very diffuse functions, whose symmetry tests can fail although nothing is wrong.

### Derivation

- Core Hamiltonian and Coulomb/exchange contractions [`SCF-EQ-001`](../formulation/scf/hartree-fock.md#scf-eq-001),
  canonical orthogonalization [`SCF-EQ-002`](../formulation/scf/hartree-fock.md#scf-eq-002) and
  the correction of its stored vectors [`SCF-EQ-006`](../formulation/scf/hartree-fock.md#scf-eq-006), with the product
  [`SCF-EQ-104`](../derivations/scf/hartree-fock.md#scf-eq-104) and the
  [analysis of the rounding errors](../derivations/scf/hartree-fock.md#rounding-errors-of-the-retained-frame),
  densities [`SCF-EQ-003`](../formulation/scf/hartree-fock.md#scf-eq-003),
  residual [`SCF-EQ-004`](../formulation/scf/hartree-fock.md#scf-eq-004),
  convergence criterion [`SCF-EQ-005`](../formulation/scf/hartree-fock.md#scf-eq-005).
- RHF energy and Fock matrix [`RHF-EQ-001`](../formulation/scf/hartree-fock.md#rhf-eq-001),
  Roothaan–Hall equations [`RHF-EQ-002`](../formulation/scf/hartree-fock.md#rhf-eq-002);
  derived in [`RHF-EQ-101`](../derivations/scf/hartree-fock.md#rhf-eq-101) and
  [`RHF-EQ-102`](../derivations/scf/hartree-fock.md#rhf-eq-102).
- UHF spin densities and Fock matrices [`UHF-EQ-001`](../formulation/scf/hartree-fock.md#uhf-eq-001),
  Pople–Nesbet equations [`UHF-EQ-002`](../formulation/scf/hartree-fock.md#uhf-eq-002),
  energy components [`UHF-EQ-003`](../formulation/scf/hartree-fock.md#uhf-eq-003),
  spin diagnostic [`UHF-EQ-004`](../formulation/scf/hartree-fock.md#uhf-eq-004);
  derived in [`UHF-EQ-101`](../derivations/scf/hartree-fock.md#uhf-eq-101) and
  [`UHF-EQ-102`](../derivations/scf/hartree-fock.md#uhf-eq-102).
- Design: [`docs/design/scf.md`](../design/scf.md) (eigenproblems and overlap,
  thresholds, iteration, input, restart, output, errors); [limits of the metric](../design/linear-algebra.md#metric-orthonormality).
- Symbolic verification: [`verify_rhf.py`](../../tools/symbolic/verify_rhf.py),
  [`verify_uhf.py`](../../tools/symbolic/verify_uhf.py), [`verify_metric.py`](../../tools/symbolic/verify_metric.py).

### Basis

- C. C. J. Roothaan, New Developments in Molecular Orbital Theory,
  *Rev. Mod. Phys.* 23, 69–89 (1951), DOI [`10.1103/RevModPhys.23.69`](https://doi.org/10.1103/RevModPhys.23.69)
  ([bibliography](../references/bibliography.md#roothaan-1951)).
- G. G. Hall, *Proc. R. Soc. Lond. A* 205, 541–552 (1951), DOI
  [`10.1098/rspa.1951.0048`](https://doi.org/10.1098/rspa.1951.0048)
  ([bibliography](../references/bibliography.md#hall-1951)).
- J. A. Pople and R. K. Nesbet, Self-Consistent Orbitals for Radicals,
  *J. Chem. Phys.* 22, 571–572 (1954), DOI [`10.1063/1.1740120`](https://doi.org/10.1063/1.1740120)
  ([bibliography](../references/bibliography.md#pople-nesbet-1954)).
- T. Helgaker, P. Jørgensen and J. Olsen (2000), Chapter 10, and P.-F. Loos
  (2026) ([bibliography](../references/bibliography.md#helgaker-jorgensen-olsen-mest),
  [bibliography](../references/bibliography.md#loos-2026)).
- For nearly dependent bases: N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd edition (2002)
  ([bibliography](../references/bibliography.md#higham-2002)); T. Ogita, S. M. Rump and S. Oishi (2005)
  ([bibliography](../references/bibliography.md#ogita-rump-oishi-2005)); B. N. Parlett (1998)
  ([bibliography](../references/bibliography.md#parlett-1998)); Å. Björck and C. Bowie (1971)
  ([bibliography](../references/bibliography.md#bjorck-bowie-1971)). The limits are rules of MahoQC;
  [verification](../verification/scf.md#metric-results).
- Verification record: [`docs/verification/scf.md`](../verification/scf.md)
  (paired and unrestricted determinant oracles, calibration of the defaults,
  cross-type comparison, black-box comparison with PySCF 2.15.1).

<a id="restricted-open-shell-hartreefock"></a>
## Restricted open-shell Hartree–Fock

### Details

ROHF uses one set of spatial orbitals with closed, open and virtual classes:
the first $N_{\beta}$ output columns are closed, the next $N_{\alpha} - N_{\beta}$
open. A single Roothaan (1960) coupling operator is diagonalized; its
eigenvalues are reported as orbital energies with the label
`roothaan_1960`. The alpha and beta densities are nested.

### Derivation

- Nested spin densities [`ROH-EQ-001`](../formulation/scf/hartree-fock.md#roh-eq-001),
  coupling operator [`ROH-EQ-002`](../formulation/scf/hartree-fock.md#roh-eq-002);
  derived in [`ROH-EQ-101`](../derivations/scf/hartree-fock.md#roh-eq-101) and
  [`ROH-EQ-102`](../derivations/scf/hartree-fock.md#roh-eq-102).
- Design: [`docs/design/scf.md`](../design/scf.md#iteration-and-final-orbitals).
- Symbolic verification: [`verify_rohf.py`](../../tools/symbolic/verify_rohf.py).

### Basis

- C. C. J. Roothaan, Self-Consistent Field Theory for Open Shells of
  Electronic Systems, *Rev. Mod. Phys.* 32, 179–185 (1960), DOI
  [`10.1103/RevModPhys.32.179`](https://doi.org/10.1103/RevModPhys.32.179)
  ([bibliography](../references/bibliography.md#roothaan-1960)).
- Verification record: [`docs/verification/scf.md`](../verification/scf.md#implementation-record-part-c).

<a id="diis-acceleration"></a>
## DIIS acceleration

### Details

From iteration 2 the next trial Fock operator is the DIIS extrapolation of
up to 8 stored (Fock, residual) pairs in the fixed orthogonal frame. In `binary128` and `mpfr` it uses up to 30 while `max_residual` and the threshold `orbital_gradient` are both below
$2^{-36}\approx1.46\cdot10^{-11}$ hartree, the default threshold of `binary64`, so that a long history helps with the last digits only
(8 pairs throughout until 2026-12-28; [reasons](../design/scf.md#diis-length)). There is no input key for this number. UHF uses
one set of coefficients for both spins. On ill conditioning, inaccuracy or
`numerical_failure` of the bordered DIIS solve, the run drops the oldest
pair and retries; with one pair left it takes a plain step. `diis_vectors`, `diis_evicted` and `diis_pruned` in each iteration
row report this; `diis_evicted` is above 1 when the residual rises above this value again. No damping or level shift is applied.

The 30 pairs take $60K^2$ numbers for $K$ functions and $120K^2$ for UHF, half as much again for a scaled copy while a trial is formed.
With few functions they make a run somewhat slower for each step; the gain is convergence within
`max_iterations`, mostly with 512 bits and in the later points of an optimization or of a frequency calculation.

### Derivation

- Affine residual minimization [`DII-EQ-001`](../formulation/scf/hartree-fock.md#dii-eq-001)
  and bordered equations [`DII-EQ-002`](../formulation/scf/hartree-fock.md#dii-eq-002);
  derived in [`DII-EQ-101`](../derivations/scf/hartree-fock.md#dii-eq-101).
- Design: [`docs/design/scf.md`](../design/scf.md#diis-proposed-numerical-test).

### Basis

- P. Pulay, *Chem. Phys. Lett.* 73, 393–398 (1980), DOI
  [`10.1016/0009-2614(80)80396-4`](https://doi.org/10.1016/0009-2614(80)80396-4)
  ([bibliography](../references/bibliography.md#pulay-1980)).
- P. Pulay, Improved SCF convergence acceleration, *J. Comput. Chem.* 3,
  556–560 (1982), DOI [`10.1002/jcc.540030413`](https://doi.org/10.1002/jcc.540030413)
  ([bibliography](../references/bibliography.md#pulay-1982)).
- Verification record: [`docs/verification/scf.md`](../verification/scf.md#implementation-record).

<a id="symmetry-constrained-scf"></a>
## Symmetry-constrained SCF

### Details

With symmetry enabled (the default) the run uses the returned projection,
adapts the retained orbital basis to the species of the
working group, and solves one block per species. Occupations follow aufbau
over whole degenerate sets (copies), or the fixed counts of
`symmetry.occupations`. When aufbau would split a degenerate set, the run
descends automatically to a subgroup and reports it. Invalid fixed counts
are refused instead. Off
(`"enabled": false`) uses the original geometry and the unblocked M3 solve,
and reports the detected group or `undetermined` with a warning if detection
or projection fails. The options are described on the
[Symmetry](symmetry.md) page.

### Derivation

- Point group, projection, species and adapted basis:
  [`SYM-EQ-001`](../formulation/symmetry/point-groups.md#sym-eq-001) to
  [`SYM-EQ-011`](../formulation/symmetry/point-groups.md#sym-eq-011); whole-copy
  spin counts [`SYM-EQ-012`](../formulation/symmetry/point-groups.md#sym-eq-012);
  derived in [`point-groups.md`](../derivations/symmetry/point-groups.md#sym-eq-101),
  including the two-electron covariance [`SYM-EQ-109`](../derivations/symmetry/point-groups.md#sym-eq-109).
- Design: [`docs/design/symmetry.md`](../design/symmetry.md#c-scf-contract)
  (filling and descent, input, output, restart).

### Basis

- M. Dupuis and H. F. King, Molecular Symmetry and Closed-Shell SCF
  Calculations. I, *Int. J. Quantum Chem.* 11, 613–625 (1977), DOI
  [`10.1002/qua.560110408`](https://doi.org/10.1002/qua.560110408)
  ([bibliography](../references/bibliography.md#dupuis-king-1977)).
- The detection and representation sources on the [Symmetry](symmetry.md#basis) page.
- Verification record: [`docs/verification/symmetry.md`](../verification/symmetry.md#implementation-record-part-c).
