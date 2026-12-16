# `mahoqc-frequencies`

Verified at M5 part E (2026-12-16, `de5cb5b`): binary64 water and OH.
See [M5 regressions](../../regressions/M000005/README.md) and the
[external Hessian and wavenumber comparison](../verification/gradients.md#black-box-comparison-plan).

Run `mahoqc-frequencies input.json > result.json` from a copy of the
[water sample](../../samples/M000005/freq-rhf-water-sto3g/README.md) or
[OH sample](../../samples/M000005/freq-uhf-oh-sto3g/README.md). Keep the two
side-cars with the output. To check an optimization, use its `final_geometry`
as `system.geometry`, keep the basis and method and remove `optimization`
and its thresholds. **This command does not optimize the molecule.** A negative
wavenumber denotes an imaginary mode. Check the reference gradient and
repeat with a different step and precision before interpreting soft modes.

<a id="input"></a>
## Input

The [SCF input](mahoqc-scf.md#input) applies except for the additions below.
Real values accept JSON numbers or decimal strings. With $p$ precision bits,
$e=2^{1-p}$; all thresholds are positive real scalars in atomic units.

| Key | Type and default | Allowed values and meaning |
| --- | --- | --- |
| `schema.name`, `schema.version` | string, integer; required | `mahoqc-input`, `2` |
| `system.geometry` | required object | `file` (XYZ path) or `atoms` (array of `element` strings and three-real `position` arrays) and `unit` (`angstrom` default or `bohr`); [geometry](input-document.md#geometry) |
| `system.charge`, `system.multiplicity` | required integers | Consistent electron counts; positive multiplicity, 1 for RHF |
| `basis.name`, `basis.shells` | string or array, exactly one | Named basis or inline shells with `atom`, `angular_momentum`, `exponents`, `coefficients` as in [integrals](mahoqc-integrals.md#the-basis-section) |
| `basis.functions` | string, `spherical` | `cartesian` or `spherical`, not `both` |
| `method.name` | required string | `rhf`, `uhf`, `rohf` |
| `method.max_iterations` | integer, 200 | At least 2, per SCF |
| `method.guess.kind` | string, `core` | `core` or `restart`, reference only |
| `method.guess.file`, `method.guess.record` | string or object, absent | Exactly one for restart: a successful SCF or SCF-gradient output at the same geometry, or its echoed restart record. Neither optimization nor frequency output is a restart source. |
| `symmetry.enabled` | Boolean, true | Apply symmetry at the reference only |
| `symmetry.point_group`, `symmetry.subgroup` | string, string or object; absent | [Request a group](symmetry.md#requested-point-group) or [select a subgroup](symmetry.md#subgroup-selection) by name or `generators` indices |
| `symmetry.occupations` | array, absent (aufbau) | [Fixed counts](symmetry.md#fixed-occupations) with `species`, `alpha`, `beta` at the reference |
| `numerics.scalar_type` | required string | `binary32`, `binary64`, `binary128`, `mpfr` as built |
| `numerics.precision_bits` | integer, 256 | Only for `mpfr`, 256 through 65536 |
| `numerics.threads` | integer, 1 | Positive, subject to [back-end limits](precision.md) |
| `numerics.thresholds.overlap_eigenvalue` | real, $64e$ | Overlap cutoff |
| `numerics.thresholds.energy_change`, `numerics.thresholds.orbital_gradient` | real, $16e^{4/5}$ and $8e^{3/4}$ | SCF convergence thresholds |
| `numerics.thresholds.symmetry_distance` | real, $16e^{3/4}L$ | [Detection tolerance](symmetry.md#detection-tolerance) |
| `numerics.thresholds.finite_difference_step` | real, $2e^{1/4}$ | From $16\sqrt e$ to 0.1 bohr inclusive |
| `frequencies.masses` | array, `[]` | Optional `frequencies` object; omit atoms to use the installed neutral-atom masses |
| `frequencies.masses[i].atom` | required integer per entry | Unique zero-based atom index in input order |
| `frequencies.masses[i].mass.value`, `frequencies.masses[i].mass.unit` | required real and string per entry | Positive finite mass and `unified_atomic_mass_unit` only |
| `output.directory`, `output.prefix`, `output.inline_limit` | strings and integer; `.`, input stem, 1024 | [Output rules](input-document.md#output); existing relative directory, plain prefix required with stdin (`-`), nonnegative limit. Both matrices are always side-cars; the reference gradient and spectra stay inline. |

Nested keys follow the [SCF-gradient restart rules](mahoqc-scf-gradient.md#guess-and-restart).
The restart must match the geometry, method, spin, basis, scalar type and
symmetry context. Use the complete record, not a partial set of orbitals.

| Object or error path | Members |
| --- | --- |
| `basis.shells` | `atom`, `angular_momentum`, `exponents`, `coefficients` |
| `symmetry.subgroup` | `generators` for object form |
| `method.guess` | The `record` holds `method`, `symmetry`, `atoms`, `n_alpha`, `n_beta`, `scalar_type`, `basis`, `inline_shells`, `orbitals` |
| `atoms` | `atomic_number`, `position` |
| `position` | Inline bohr `unit`, `shape`, `values`, optional `complex`; no `file`, `element_type`, `precision_bits`, `byte_order`, `symmetry`, `sha256` |
| `orbitals.<spin>` | `occupations`, `coefficients` for `spatial` or `alpha` and `beta` |
| `coefficients` | Side-car `unit`, `shape`, `file`, `element_type`, `precision_bits` for MPFR, `complex`, `byte_order` for binary, `symmetry`, `sha256`; no inline `values` |
| `results.symmetry` (SCF or SCF-gradient restart source only) | [SCF record](mahoqc-scf.md#symmetry-results): `enabled`, `detected`, `working`, `detected_group`, `requested_group`, `working_group`, `selection`, `center`, `axes`, `working_axes`, `higher_symmetry_unresolved`, `geometry_used`, `symmetrized_geometry`, `displacements`, `max_displacement`, `species`, `blocks`, `descent`, `constrained`, `occupations` as applicable |

For example, `"frequencies":{"masses":[{"atom":1,"mass":{"value":"2","unit":"unified_atomic_mass_unit"}}]}`
assigns a constructed 2 u mass, not the measured mass of deuterium. The
mass changes the analysis, not the electronic structure or Hessian. If all
atoms have overrides, the isotope data directory need not exist.

<a id="output"></a>
## Output

Standard output is one [version 3 document](outputs.md). `input` echoes the
settings with defaults. An explicit step keeps its exact decimal spelling
and JSON kind in `input`; the omitted default and the effective step in
`thresholds` use working precision. `thresholds` also includes `gradient_symmetry`
(reference force gate in hartree per bohr) and `energy_resolution`
(reference energy noise scale in hartree). `provenance.data_files` includes
`isotope_masses` when the table was read. For $N$ atoms and $v$ vibrations,
`results` contains:

| Member | Meaning |
| --- | --- |
| `reference` | `results.reference.symmetry` is the frequency run's symmetry record; `geometry` in bohr after any projection; `energy` (`total`, `one_electron`, `two_electron`, `nuclear_repulsion`, hartree), `gradient` (3 by N, hartree per bohr), [SCF `symmetry`](mahoqc-scf.md#output) |
| `masses` | In atom order: `atom`, `mass` in `electron_mass`, `mass_input` in `unified_atomic_mass_unit`, `source` (`input` or `table`), `mass_number` (null for input) |
| `hessian` | Symmetric $3N$ by $3N$ side-car, `hartree_per_bohr_squared`, x,y,z within each atom |
| `hessian_asymmetry` | Maximum absolute entry of the discarded antisymmetric part, same unit |
| `external_modes` | `count` (3 for one atom, 5 linear, 6 nonlinear), `residual_coupling` to internal motion and `residual_curvature` within rigid motion, both maximum absolute entries in `hartree_per_bohr_squared_per_electron_mass` |
| `harmonic_energies`, `wavenumbers` | Signed length-v arrays, hartree and `reciprocal_centimeter`, ascending squared frequency |
| `imaginary_count` | Number of negative eigenvalues; no clipping |
| `normal_modes` | Dimensionless $3N$ by $v$ side-car of mass-weighted orthonormal columns. Divide each atom's components by the square root of its mass for Cartesian displacements. Signs and bases within degeneracies can vary. A single atom has zero columns and empty spectra. |
| `displacements` | `count` (6N), `total_scf_iterations` excluding the reference, dimensionless `min_branch_overlap`, `max_slope_ratio`, `max_curvature_ratio` (residual divided by gate) |
| `symmetry_defect` | Maximum absolute Hessian change under a working operation, `hartree_per_bohr_squared`, null with symmetry off |

Side-car names use `hessian` and `normal_modes` under the standard
[naming and encoding rules](outputs.md); restart coefficients, when used,
are archived with the input as for SCF. No SCF result matrices are written.

## Warnings, errors and exit status

Success exits 0. [SCF](mahoqc-scf.md) and [gradient](mahoqc-scf-gradient.md)
warnings apply. A reference overlap eigenvalue within the gap gate of the
cutoff warns of possible loss of differentiability. Projected force above
$16\sqrt e$ warns of a non-stationary geometry. Imaginary modes produce a
warning with the count. Symmetric optimization alone does not prove a minimum.

Failure exits 1 with `error` instead of results. Validation or calculation
failure publishes no new files, including restart archives. A late
`io_failure` at `output.directory` can leave complete files or replace
older ones; see [recovery advice](outputs.md#side-car-files). Invalid sections, steps or
masses are `invalid_input` at the offending key; a missing isotope names the
atom at `frequencies.masses` before SCF. An unreadable table is `io_failure`,
a digest mismatch `invalid_input`. The common geometry, basis, integral,
restart, precision, side-car and symmetry errors apply. Failed SCF convergence
is `not_converged` with evaluation context. Changed rank, unresolved overlap
gap, coincident displaced nuclei, nonfinite results and failed overlap, slope
or curvature checks are `numerical_failure`. Branch messages identify the
zero-based Cartesian coordinate and sign or sign pair. No retries.

- Insufficient initial overlap rank (including zero): `invalid_input` at
  `basis`, `Retained overlap rank <r>; required count <n>`. A displaced
  change, including zero or nonzero below occupancy, is `numerical_failure`
  at null location with evaluation and old/new ranks before carrying or solving.
- A legal step can still be unresolved at a projected reference coordinate.
  Both represented lengths must be finite, positive and within $h\sqrt e$
  of $h$. Otherwise `numerical_failure` at null location names the coordinate
  and sign. Recenter the input or use higher precision. This screen does not
  guarantee translation invariance in finite precision.
- A failed consistency check is `numerical_failure` at null location, not
  proof of a state switch. For example, compressed RHF/STO-3G H2 at 1 bohr
  can fail curvature even at 0.005 bohr. A smooth fourth-order residual can
  scale like the gate. Try the default or a smaller well-resolved step and
  check step sensitivity, convergence and occupations; success is not guaranteed.

## Harmonic analysis

### Details

All $6N$ displaced SCFs start from carried reference orbitals without symmetry
blocking. The [branch checks](../design/gradients.md#branch-consistency) test
energy consistency with the gradients and require occupied overlap of at least
$1/\sqrt2$. These longitudinal tests and finite overlap cannot certify branch
identity or all mixed derivatives. Mass weighting and removal
of rigid translations and rotations precede diagonalization. A smaller step
reduces truncation but magnifies gradient noise, particularly in binary32;
use binary64 or wider to check small splittings. Higher precision does not
make the input geometry stationary. No mode species, intensities or thermal
corrections are computed.

### Derivation

[Design](../design/gradients.md#hessian-and-frequencies), [difference error
`FRQ-EQ-106`](../derivations/gradients/harmonic-frequencies.md#frq-eq-106),
[equations of motion `FRQ-EQ-101`](../derivations/gradients/harmonic-frequencies.md#frq-eq-101),
[Hessian `FRQ-EQ-001`](../formulation/gradients/harmonic-frequencies.md#frq-eq-001),
[masses `FRQ-EQ-002`](../formulation/gradients/harmonic-frequencies.md#frq-eq-002),
[projection `FRQ-EQ-003`](../formulation/gradients/harmonic-frequencies.md#frq-eq-003),
[modes `FRQ-EQ-004`](../formulation/gradients/harmonic-frequencies.md#frq-eq-004),
[quanta and wavenumbers `FRQ-EQ-005`](../formulation/gradients/harmonic-frequencies.md#frq-eq-005).

### Basis

[Pulay (1969)](../references/bibliography.md#pulay-1969), DOI 10.1080/00268976900100941;
[Mohr et al. (2025), CODATA 2022](../references/bibliography.md#codata-2022), DOI 10.1063/5.0279860.
Neutral atomic masses: AME2020, [Wang et al. (2021)](../references/bibliography.md#wang-2021),
DOI 10.1088/1674-1137/abddaf, [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/);
selection and format by MahoQC. Selection criterion: [Meija et al. (2016)](../references/bibliography.md#meija-2016),
DOI 10.1515/pac-2015-0503, Table 1 Column 9 (CC BY-NC-ND 4.0; cited only).
The data are **not human-checked**. Two AI transcriptions shared the PDF
text layer; separate AI image comparisons and their limits are recorded in
[verification](../verification/gradients.md#part-d-implementation-record).
