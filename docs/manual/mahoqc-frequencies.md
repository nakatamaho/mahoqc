# `mahoqc-frequencies`

Verified at M11

Harmonic frequencies from central differences of analytic gradients: of Hartree–Fock, or with `method.correlation` since M10 of the [second-order energy](#frequencies-with-mp2) (`"mp2"`) and since M11 of [CCSD and CCSD(T)](#frequencies-with-cc) (`"ccsd"`, `"ccsd(t)"`). MP2 frequencies were added in M10 part E by an AI agent (2026-12-29); the owner accepted them on 2026-12-30. Small molecules have been compared with [second differences of energies and with another program](../verification/mp2-gradients.md#part-e-step-3).
Those with coupled cluster were added in M11 part F by an AI agent (2026-12-31); reviewed and judged by AI agents; the owner accepted them on 2027-01-01. One row of a Hessian has been compared with [second differences of energies](../verification/cc-gradients.md#part-f-results), and nothing with another program.

See [M5](../../regressions/M000005/README.md), [M10](../../regressions/M000010/README.md#gradients) and [M11 regressions](../../regressions/M000011/README.md) and the
[external Hessian and wavenumber comparison](../verification/gradients.md#black-box-comparison-plan).

Run `mahoqc-frequencies input.json > result.json` from a copy of the
[water sample](../../samples/M000005/freq-rhf-water-sto3g/README.md) or
[OH sample](../../samples/M000005/freq-uhf-oh-sto3g/README.md), with MP2 of the
[M10 water sample](../../samples/M000010/mp2-freq-water/README.md), with CCSD(T) of the
[M11 one](../../samples/M000011/cc-freq-water/README.md). Keep the two
side-cars with the output.

To check an optimization, set `system.geometry` to `results.final_geometry`.
Keep the basis, method name and compatible controls, remove `optimization`
and its thresholds, and choose a fresh `output.prefix`. After movement,
neither the original restart file nor the [optimizer's echoed guess](mahoqc-optimize.md#guess-and-restart)
fits the new geometry. Omit `method.guess` for core or use a compatible SCF
or SCF-gradient restart at the final geometry with matching scalar and
symmetry context. Neither optimization nor frequency output is a restart source.

**This command does not optimize the molecule.** A negative
wavenumber denotes an imaginary mode. Check the reference gradient and
repeat with a different step and precision before interpreting soft modes.

<a id="input"></a>
## Input

The [SCF input](mahoqc-scf.md#input) applies except for the additions below. The keys marked **MP2** are accepted with `method.correlation` `"mp2"` only, those marked **CC** with `"ccsd"` and `"ccsd(t)"` only; they are unknown keys otherwise.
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
| `method.correlation` | string, `"none"` | `"none"`, `"mp2"`, `"ccsd"` or `"ccsd(t)"`, with each of the three methods: [frequencies with MP2](#frequencies-with-mp2), [with coupled cluster](#frequencies-with-cc). Only this program and [`mahoqc-optimize`](mahoqc-optimize.md) know the key |
| `method.max_iterations` | integer, 200 | At least 2, per SCF |
| `mp2` | object, optional | **MP2.** `mp2.frozen_core` and `mp2.memory_mib` |
| `mp2.frozen_core` | integer, 0 | **MP2.** Zero through the smaller spin population: lowest occupied orbitals of each spin that are frozen, at every geometry |
| `mp2.memory_mib` | integer, 512 | **MP2.** 1 through 8796093022207 MiB, for [each phase](mahoqc-mp2-gradient.md#memory) of each evaluation apart. It must be enough for the displaced points too, which run without symmetry and can need more; the reference tests this first |
| `mp2_gradient` | object, optional | **MP2.** `mp2_gradient.max_iterations` alone |
| `mp2_gradient.max_iterations` | integer, 200 | **MP2.** At least 1. Steps of the solver of the response equation in each evaluation |
| `mp2_gradient.density` | none | **Refused**, also as `{}`: density matrices belong to one geometry. Run [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md) there |
| `cc` | object, optional | **CC.** The five keys below. `cc.model` is **refused**: `method.correlation` names the model |
| `cc.formulation` | string, `auto` | **CC.** `closed_shell` (RHF only), `spin_orbital` or `auto`, as for [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md#input) |
| `cc.frozen_core` | integer, 0 | **CC.** As `mp2.frozen_core` |
| `cc.max_iterations` | integer, 300 for `mpfr`, else 100 | **CC.** At least 2. Evaluations of the amplitudes, and as many again of the multipliers, at every point |
| `cc.diis_size` | integer, 8 | **CC.** 0 through 8, for both iterations |
| `cc.memory_mib` | integer, 512 | **CC.** 1 through 8796093022207 MiB, for [each phase](mahoqc-cc-gradient.md#memory) of each evaluation apart. The plans do not depend on symmetry: that of the reference is that of all points |
| `cc_gradient` | object, optional | **CC.** `cc_gradient.max_iterations` alone |
| `cc_gradient.max_iterations` | integer, 200 | **CC.** At least 1. Steps of the solver of the response equation in each evaluation |
| `cc_gradient.density` | none | **Refused**, also as `{}`. Run [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md) there |
| `method.guess` | object, omitted means core | Reference only |
| `method.guess.kind` | string, required in object | `core` (neither selector) or `restart`; `{}` fails at `method.guess.kind` |
| `method.guess.file`, `method.guess.record` | string or object, absent | Exactly one for restart: a successful SCF or SCF-gradient output at the same geometry, or its echoed restart record. Neither optimization nor frequency output is a restart source. |
| `symmetry.enabled` | Boolean, true | Apply symmetry at the reference only |
| `symmetry.point_group`, `symmetry.subgroup` | string, string or object; absent | [Request a group](symmetry.md#requested-point-group) or [select a subgroup](symmetry.md#subgroup-selection) by name or `generators` indices |
| `symmetry.occupations` | array, absent (aufbau) | [Fixed counts](symmetry.md#fixed-occupations) with `species`, `alpha`, `beta` at the reference |
| `numerics.scalar_type` | required string | `binary32`, `binary64`, `binary128`, `mpfr` as built |
| `numerics.precision_bits` | integer, 256 | Only for `mpfr`, 256 through 65536 |
| `numerics.threads` | integer, 1 | Positive, subject to [back-end limits](input-document.md#numerics) |
| `numerics.thresholds.overlap_eigenvalue` | real, $64e$ | Overlap cutoff |
| `numerics.thresholds.energy_change`, `numerics.thresholds.orbital_gradient` | real, $16e^{4/5}$ and $8e^{3/4}$ | SCF convergence thresholds. With MP2 the reference is tested against the smaller one of request and default, and so is the [noise](mahoqc-optimize.md#noise-with-mp2) formed |
| `numerics.thresholds.mp2_response` | real, $8e^{3/4}$ hartree | **MP2.** Largest residual of the response equation. The smaller one of the request and the default is applied |
| `numerics.thresholds.cc_residual`, `numerics.thresholds.cc_multipliers` | real, $\max(8e^{3/4},32\,e\,n)$ hartree | **CC.** Norms of the residuals of the amplitudes and of the multipliers, $n$ the number of retained orbitals. These and the two next ones are [never looser than their defaults](mahoqc-cc-gradient.md#thresholds) |
| `numerics.thresholds.cc_energy_change`, `numerics.thresholds.cc_response` | real, $16e^{4/5}$ and $8e^{3/4}$ hartree | **CC.** Last change of the CCSD energy; largest residual of the response equation |
| `numerics.thresholds.symmetry_distance` | real, $16e^{3/4}L$ | [Detection tolerance](symmetry.md#detection-tolerance) |
| `numerics.thresholds.finite_difference_step` | real, $2e^{1/4}$ | From $16\sqrt e$ to 0.1 bohr inclusive |
| `frequencies.masses` | array, `[]` | Optional `frequencies` object; omit atoms to use the installed neutral-atom masses |
| `frequencies.masses[i].atom` | required integer per entry | Unique zero-based atom index in input order |
| `frequencies.masses[i].mass.value`, `frequencies.masses[i].mass.unit` | required real and string per entry | Positive finite mass and `unified_atomic_mass_unit` only |
| `output.directory`, `output.prefix`, `output.inline_limit` | strings and integer; `.`, input stem (none on stdin), 1024 | [Output rules](input-document.md#output); existing relative directory, plain prefix required with stdin (`-`), nonnegative limit. Both matrices are always side-cars; the reference gradient and spectra stay inline. |

Follow the [SCF archive rules, occupied-copy checks and directory example](mahoqc-scf.md#restart-archive).
Keep the archived coefficient files and use a fresh prefix. Loading errors
report `method.guess.file` or `method.guess.record`, not a nested key.

| Object | Members |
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

The [common envelope](input-document.md#top-level-sections) checks section
types and threshold names early. Then follow [SCF validation](mahoqc-scf.md#validation-order)
through method and SCF settings, symmetry, nuclear energy (58 nuclei maximum
in binary32), basis and integrals. With MP2 follow `mp2`, `mp2_gradient` and `mp2_response` in this order, with coupled cluster `cc`, `cc_gradient` and the four `cc_` thresholds; `method.correlation` itself is checked with the keys of `method`. Only then is the step value checked,
followed by `frequencies` keys, mass rows and table resolution, all before
initial rank reduction, restart loading and SCF. Empty shells on neutral He
RHF fail before reduction (`invalid_input`, null, `Invalid RHF problem or options`).

<a id="output"></a>
## Output

Usable stdout receives one [version 3 document](outputs.md). `input` echoes the
settings with defaults and any [optional symmetry distance override](outputs.md#the-output-document).
An explicit step keeps its exact decimal spelling
and JSON kind in `input`; the omitted default and the effective step in
`thresholds` use working precision. `thresholds` also includes `gradient_symmetry`
(reference force gate in hartree per bohr) and `energy_resolution`
(reference energy noise scale in hartree). With MP2 `input` has both members of `mp2`, `mp2_gradient.max_iterations` and `mp2_response` too, and `correlation` if it was given; `thresholds` has those of [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md#output) for the reference and `gradient_noise`, the [scale of the noise](mahoqc-optimize.md#noise-with-mp2) that the checks of each pair use, hartree per bohr. With coupled cluster the same holds with `cc` (without `model`), `cc_gradient.max_iterations`, the four `cc_` thresholds and [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md#output); `cc_residual` and `cc_energy_change` stand before `finite_difference_step`. `provenance.data_files` includes
`isotope_masses` when the table was read. For $N$ atoms and $v$ vibrations,
`results` contains:

| Member | Meaning |
| --- | --- |
| `reference` | `results.reference.symmetry` is the frequency run's symmetry record; `geometry` in bohr after any projection; `energy` (`total`, `one_electron`, `two_electron`, `nuclear_repulsion`, hartree), `gradient` (3 by N, hartree per bohr), [conditional SCF symmetry fields](mahoqc-scf.md#symmetry-results). With MP2 `energy` keeps the energies of the determinant and adds `mp2_total`, the number of `mahoqc-mp2`, and `mp2_corrected`, the one that is [differentiated](mahoqc-optimize.md#two-energies); `gradient` is that of the total; [`mp2`](mahoqc-mp2.md#output) and [`mp2_gradient`](mahoqc-mp2-gradient.md#output) follow, the latter with `gradient_terms` as last member and `density.frame` null, since this program writes no orbitals. With coupled cluster `cc_total`, `cc_corrected`, [`cc`](mahoqc-cc.md#output) and [`cc_gradient`](mahoqc-cc-gradient.md#output) take their places |
| `masses` | In atom order: `atom`, `mass` in `electron_mass`, `mass_input` in `unified_atomic_mass_unit`, `source` (`input` or `table`), `mass_number` (null for input) |
| `hessian` | Symmetric $3N$ by $3N$ side-car, `hartree_per_bohr_squared`, x,y,z within each atom |
| `hessian_asymmetry` | Maximum absolute entry of the discarded antisymmetric part, same unit |
| `external_modes` | `count` (numerical rigid rank, typically 3 for one atom, 5 linear, 6 nonlinear), `residual_coupling` to internal motion and `residual_curvature` within rigid motion, both maximum absolute entries in `hartree_per_bohr_squared_per_electron_mass` |
| `harmonic_energies`, `wavenumbers` | Signed length-v arrays, hartree and `reciprocal_centimeter`, ascending squared frequency |
| `imaginary_count` | Number of negative eigenvalues; no clipping |
| `normal_modes` | Dimensionless $3N$ by $v$ side-car of mass-weighted orthonormal columns. Divide each atom's components by the square root of its mass for Cartesian displacements. Signs and bases within degeneracies can vary. A single atom has zero columns and empty spectra. |
| `displacements` | `count` (6N), `total_scf_iterations` excluding the reference, dimensionless `min_branch_overlap`, `max_slope_ratio`, `max_curvature_ratio` (residual divided by gate); with a correlated energy `mp2` or `cc`, [below](#displacements-with-mp2) |
| `symmetry_defect` | Maximum absolute Hessian change under a working operation, `hartree_per_bohr_squared`, null with symmetry off |

<a id="displacements-with-mp2"></a>
Members of `displacements.mp2`, all over the displaced points **without** the reference:

| Member | Content |
| --- | --- |
| `total_response_iterations` | Steps of the solver, all points together |
| `max_response_residual`, `max_condition_residual` | Largest remainder of the response equation, largest residual of the conditions of the determinant, hartree |
| `max_multiplier` | Largest element of a solution, `dimensionless` |
| `max_energy_correction` | Largest magnitude of $E_{\mathrm{rc}}-E_{\mathrm{raw}}$, hartree |
| `max_frozen_active_mixing` | Largest [mixing](mahoqc-optimize.md#exchange-of-frozen-orbitals) of frozen and active orbitals over points and spins, `dimensionless`; null if no spin has both kinds |
| `negative_curvature_points`, `near_singular_points` | Number of points with this [observation](mahoqc-optimize.md#observations-along-a-path) |

<a id="displacements-with-cc"></a>
`displacements.cc` begins with these and then has the same ones; `max_energy_correction` is that of [amplitudes and orbitals](mahoqc-cc-gradient.md#two-energies) together:

| Member | Content |
| --- | --- |
| `total_amplitude_iterations`, `total_multiplier_iterations` | Evaluations, all points together |
| `max_amplitude_residual`, `max_multiplier_residual` | Largest norm that was reached, hartree |
| `max_norm_changes` | `amplitude_singles`, `amplitude_doubles`, `multiplier_singles`, `multiplier_doubles`: largest change of the norm from the reference to a displaced point. At a normal point of the order of the step or smaller; a [larger one](#cc-solution-of-a-point) is a sign of another solution |

After archiving any restart coefficients as for SCF, publish `hessian` then
`normal_modes` under the standard [naming and encoding rules](outputs.md#side-car-files).
No SCF result matrices are written.

<a id="warnings-errors-and-exit-status"></a>
## Warnings, errors and exit status

Success exits 0. Applicable messages appear in this order:

1. [Reference SCF notices](mahoqc-scf.md#warnings-errors-and-exit-status):
   off-mode detection failure, constraint, descent, tie, dropped modes.
2. `Reference overlap eigenvalue within the cutoff gap gate; the energy may not be differentiable`
   if any absolute reference eigenvalue–cutoff difference is strictly below the gap gate.
3. [Gradient notices](mahoqc-scf-gradient.md#warnings-errors-and-exit-status)
   from reference then displacements, distinct strings in evaluation order.
   With MP2 this group also has, once each, the sentence of `mahoqc-mp2-gradient` on [stability](mahoqc-mp2-gradient.md#stability-and-the-response) after the notices of the reference, for ROHF both of [`mahoqc-mp2`](mahoqc-mp2.md#warnings-errors-and-exit-status) before them, and the two texts on [observations](mahoqc-optimize.md#warnings-errors-and-exit-status) of the response, each at the place of the first evaluation that made it.
   With coupled cluster likewise: for UHF and ROHF the sentence of [`mahoqc-cc`](mahoqc-cc.md#warnings-errors-and-exit-status) on the spin before the notices of the reference, that on stability after them, and, always and once, `The coupled-cluster solution was reached from zero amplitudes at every evaluation; no check identifies it among several solutions or shows that all evaluations follow the same one.`
4. `Frequencies at a non-stationary geometry` if the largest absolute reference
   gradient component after **unweighted** rigid removal about the centroid
   exceeds $16\sqrt e$ hartree/bohr. This is not mass or species projection.
5. `Imaginary modes: <n>` for a positive imaginary count. Symmetric
   optimization alone does not prove a minimum.

Failure exits 1 with `error` instead of results. Validation or calculation
failure publishes no new files, including restart archives. A late
`io_failure` at `output.directory` can leave complete files or replace
older ones on create, write or rename; see [recovery advice](outputs.md#side-car-files).
Invalid steps give `invalid_input` at `numerics.thresholds.finite_difference_step`.
Under `frequencies.masses[i]`, repeated or out-of-range indices fail at
`.atom`, wrong units at `.mass.unit`, malformed numbers at `.mass.value`,
nonpositive or conversion-overflow masses at `.mass` (`invalid_input`).
The [84-element table](installation.md#isotope-data) has no fallback:
missing element, empty or relative `MAHOQC_ISOTOPE_DATA_DIR` or digest
mismatch gives `invalid_input` at `frequencies.masses`; unlocatable or
unreadable data gives `io_failure` there.

After the [group prefix](outputs.md#error-documents), reference SCF
nonconvergence (`not_converged`) and gradient errors carry `Evaluation 1 (reference): `,
not pre-solve validation. Displaced provider errors carry `Evaluation <n> (coordinate <k> +h): `
or `-h`, with zero-based Cartesian index. Stencil and pair checks are outside
that wrapper. [Gradient errors](mahoqc-scf-gradient.md#warnings-errors-and-exit-status)
include nuclear gradient overflow (`invalid_input`, `system.geometry`),
derivative range (`numerical_failure`, `basis.name` or `basis.shells[i]`)
and `Nonfinite gradient symmetry defect` (`numerical_failure`, null).
With MP2 the errors of memory, core, energy, densities, response and gradient of [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md#warnings-errors-and-exit-status) come with the prefix of their evaluation, the reference included, and keep their location.
Two more are shared with [`mahoqc-optimize`](mahoqc-optimize.md#warnings-errors-and-exit-status): `Frozen and active orbitals of spin <alpha or beta> were exchanged (overlap <v> above 1/sqrt(2))` and `MP2 path: nonfinite scale of the energy`, `numerical_failure` at null. One is of this program alone, at the reference: `MP2 <phase> phase needs at least <n> bytes for the displaced points, which run without symmetry`, `invalid_input` at `mp2.memory_mib`. The errors of the new keys are those of the page of `mahoqc-optimize`.
With coupled cluster, which refuses a [complex scalar type](input-document.md#complex-types) as `unsupported`, those of [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md#warnings-errors-and-exit-status) take their place, and the texts of a path begin with `CC path:`; there is no other plan for displaced points and no floor of forces.
Unresolved overlap gap, coincident displaced nuclei and failed overlap,
slope or curvature checks give `numerical_failure`. No retries.

For harmonic analysis use mass-weighted rigid vectors about the center of
mass. Two orthogonalization passes retain a direction only for squared
residual strictly above $64e\max(1,\gamma)$, with $\gamma$ the maximum raw
squared vector norm. Scale and near-linearity can change the rank.
`Nonfinite rigid-motion vector` or `Unresolved rigid-motion rank` (not 3 for
one atom or below 5 for multiple atoms) gives `numerical_failure`, null.

- A [nearly dependent basis](mahoqc-scf.md#nearly-dependent-bases) at the reference or a displaced
  geometry: `numerical_failure`, null, as for `mahoqc-scf`.
- Insufficient initial overlap rank for a nonempty basis (including zero): `invalid_input` at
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
  with symmetry off in binary64 can fail curvature even at 0.005 bohr
  (below the binary32 step floor). A smooth fourth-order residual can
  scale like the gate. Try the default or a smaller well-resolved step and
  check step sensitivity, convergence and occupations; success is not guaranteed.

<a id="harmonic-analysis"></a>
## Harmonic analysis

### Details

All $6N$ displaced SCFs start from carried reference orbitals without symmetry
blocking. This helps them to stay in the state of the reference, which a start from the core Hamiltonian
[may leave](mahoqc-scf.md#higher-state). The [branch checks](../design/gradients.md#branch-consistency) test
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

<a id="frequencies-with-mp2"></a>
## Frequencies with MP2

### Details

`"method": {"name": "rhf", "correlation": "mp2"}` (`uhf` and `rohf` likewise) differentiates the gradient of the second-order energy of [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md#second-order-gradient). First optimize [with MP2](mahoqc-optimize.md#optimization-with-mp2), with the same basis, `method` and `mp2`. A geometry optimized without MP2 is in general not stationary with it, and the output warns only if the gradient exceeds the [limit of the warning](#warnings-errors-and-exit-status). For the water example of that page, `system.geometry` set to its `results.final_geometry`:

```json
{
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"charge": 0, "multiplicity": 1, "geometry": {"unit": "bohr", "atoms": [
    {"element": "O", "position": [6.439929115977542e-17, 0.0, -0.1032884016590333]},
    {"element": "H", "position": [1.4374444776879909, 0.0, 1.1622910470831718]},
    {"element": "H", "position": [-1.437444477687991, 0.0, 1.1622910470831722]}]}},
  "basis": {"name": "sto-3g"},
  "method": {"name": "rhf", "correlation": "mp2"},
  "mp2": {"frozen_core": 1},
  "numerics": {"scalar_type": "binary64"},
  "output": {"prefix": "freq"}
}
```

gives 2075.34, 3799.15 and 4058.21 cm⁻¹ and in `displacements` 18 points, 92 steps of the response equation, `max_slope_ratio` 0.44 and `max_frozen_active_mixing` $5\cdot10^{-6}$. These are illustrations and no reference values.

<a id="state-of-an-open-shell"></a>
**The state of an open shell.** The reference is solved anew, from the core Hamiltonian if nothing else is asked for, and can end in [another state](mahoqc-scf.md#higher-state) than the optimization. **Compare `reference.energy.total` with `final_energy.total` of the optimization.** An example is OH, UHF in 6-31G with one frozen orbital, symmetry off, optimized from O (0, 0.125, 0) and H (0.3125, 0, 1.875) bohr:

| Run at the final geometry | State | Hartree–Fock; MP2, hartree | Wavenumber, cm⁻¹ |
| --- | --- | ---: | ---: |
| End of the optimization | ${}^2\Pi$ | -75.362664; -75.451770 | |
| Default start | ${}^2\Sigma^+$ | -75.209061; -75.295070 | 3474.94, **wrong state** |
| Occupations fixed as below | ${}^2\Pi$ | -75.362664; -75.451770 | 3551.27 |
| Archived orbitals of the optimization | ${}^2\Pi$ | -75.362664; -75.451770 | 3551.27 |

The default run gives two warnings that hint at it, on a geometry that is not stationary and on negative curvature, and no error. Two ways to keep the state:

1. *[Fixed counts](symmetry.md#fixed-occupations)* at the reference. For this molecule, basis and state, and for no other:

   ```json
   "symmetry": {"enabled": true, "subgroup": "C2v", "occupations": [
     {"species": "R1.2", "alpha": 1, "beta": 1},
     {"species": "R1.3", "alpha": 1, "beta": 0},
     {"species": "R1.4", "alpha": 3, "beta": 3}]}
   ```

   Names and counts of another molecule are in `results.symmetry` of a `mahoqc-scf` run that ends in the wanted state.
2. *The archived orbitals* of the optimization, for a reference without symmetry. The output of `mahoqc-optimize` is refused as `method.guess.file`, but a [record](mahoqc-scf.md#restart-archive) can be written from it: `method.guess` is `{"kind": "restart", "record": {...}}` with `method` and `symmetry` (`{"enabled": false}`) of the run, `atoms` from `final_geometry` (atomic numbers and positions), `n_alpha` and `n_beta` from `final_scf.electron_counts`, `scalar_type` from `provenance`, `basis` from `final_scf`, `inline_shells` null for a named basis, and in `orbitals` for each spin `occupations` and `coefficients` of `final_scf.orbitals`. The coefficient files must lie in `output.directory`; take another `output.prefix`.

**Cost.** $6N$ displaced points and the reference: $6N+1$ gradients of `mahoqc-mp2-gradient`, each with its own SCF and response equation, one after the other.

**What the checks see.** The energies in the [checks of each pair](../design/gradients.md#branch-consistency) are the corrected ones. With residuals $r$ of the SCF and $s$ of the response their errors are of the order of $r^2$ and $r\,s$, those of the plain MP2 energies of the order of $r$ ([two energies](mahoqc-mp2-gradient.md#two-energies)); with the plain ones correct runs could be refused. The noise is $\varepsilon_g$ of [this section](mahoqc-optimize.md#noise-with-mp2).

- An [exchange](mahoqc-optimize.md#exchange-of-frozen-orbitals) of frozen and active orbitals between the reference and a displaced point is an error, as is a small overlap of the occupied spaces. Choose another `mp2.frozen_core` or a smaller step.
- The displaced points run without symmetry. **With ROHF one of them can fall to a solution of lower symmetry** than the reference. A large change is refused; a small one can pass and falsify the frequencies.
- Near a singular response equation a check **can refuse a correct run**, and a passed check proves nothing. Compare another `finite_difference_step`, thresholds a hundred times smaller, or a wider type.
- The warning on negative curvature can come from a displaced point. Only the flags in `reference.mp2_gradient.response` speak of the reference; the counts are those of the displaced points. **Neither is a test of stability.**

### Derivation

The Hessian is [`FRQ-EQ-001`](../formulation/gradients/harmonic-frequencies.md#frq-eq-001) with the gradient [`RSP-EQ-020`](../formulation/gradients/correlated-gradients.md#rsp-eq-020). Errors of energies and gradients in the checks: [`PTH-EQ-004`](../formulation/gradients/correlated-paths.md#pth-eq-004) and the condition [`PTH-EQ-005`](../formulation/gradients/correlated-paths.md#pth-eq-005). Exchange: [`PTH-EQ-001`](../formulation/gradients/correlated-paths.md#pth-eq-001), [`PTH-EQ-002`](../formulation/gradients/correlated-paths.md#pth-eq-002). [Design](../design/mp2-gradients.md#paths).

### Basis

The gradient: [Handy et al. (1985)](../references/bibliography.md#handy-1985), DOI 10.1016/0009-2614(85)87031-7, and the other sources of [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md#gradient-verification); masses and constants as [above](#harmonic-analysis). The measure of the exchange and the scale of the noise are choices of this project.
Verification: [checks with planted errors and the programs](../verification/mp2-gradients.md#part-e-step-2), [evaluator](../verification/mp2-gradients.md#part-e-results), [Hessian and wavenumbers against energies and another program](../verification/mp2-gradients.md#part-e-step-3).

<a id="frequencies-with-cc"></a>
## Frequencies with CCSD and CCSD(T)

### Details

`"method": {"name": "rhf", "correlation": "ccsd(t)"}` (`"ccsd"`, `uhf` and `rohf` likewise) differentiates the gradient of [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md#cc-gradient). First optimize [with the same model](mahoqc-optimize.md#optimization-with-cc), basis and `cc`. For the water example of that page, `system.geometry` set to its `results.final_geometry`:

```json
{
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"charge": 0, "multiplicity": 1, "geometry": {"unit": "bohr", "atoms": [
    {"element": "O", "position": [6.567307718624454e-17, 0.0, -0.11997675736566915]},
    {"element": "H", "position": [1.452863214332997, 0.0, 1.1706352249364897]},
    {"element": "H", "position": [-1.4528632143329971, 0.0, 1.1706352249364904]}]}},
  "basis": {"name": "sto-3g"},
  "method": {"name": "rhf", "correlation": "ccsd(t)"},
  "cc": {"frozen_core": 1},
  "numerics": {"scalar_type": "binary64"},
  "output": {"prefix": "freq"}
}
```

gives 2039.50, 3573.91 and 3814.65 cm⁻¹ and in `displacements` 18 points, 288 evaluations of the amplitudes and 234 of the multipliers, `max_slope_ratio` 0.42, and `max_norm_changes` of at most $4\cdot10^{-5}$. These are illustrations and no reference values.

What the [section on MP2](#frequencies-with-mp2) says about the [state of an open shell](#state-of-an-open-shell), about ROHF at displaced points, the exchange of frozen orbitals and negative curvature holds here too. The noise that the checks of each pair use has [more terms](mahoqc-optimize.md#noise-with-cc).

<a id="cc-solution-of-a-point"></a>
**The solution at each point.** The amplitudes start from zero at every point, and [no check identifies the solution](mahoqc-cc-gradient.md#another-solution).

- *The reference.* If the geometry is stretched, or the reference is solved anew after an optimization, the SCF can end on **another determinant**, and all displaced points follow it. Compare `reference.energy.total` and `reference.energy.cc_corrected` with `final_energy` of the optimization. In this example, binary64 with default thresholds, expect agreement within about $10^{-10}$ hartree. Elsewhere allow for the scalar type, the convergence and the rounding of the geometry: in `binary32` the same molecule differs by $2.5\cdot10^{-5}$ hartree in the **same** state. If a larger difference remains, compare the occupations and the norms, and repeat both runs with tighter thresholds or a wider type. Only if the state is another one, fix it as for [open shells](#state-of-an-open-shell); this concerns closed shells too.
- *A displaced point* that went to another solution changes its energy and its gradient. The checks of the slope and the curvature of each pair refuse a large jump, and `max_norm_changes` shows it. A solution that lies near the first one can pass both.

**Cost.** $6N+1$ runs of `mahoqc-cc-gradient`, one after the other.

### Derivation

The Hessian is [`FRQ-EQ-001`](../formulation/gradients/harmonic-frequencies.md#frq-eq-001) with the gradient [`CCG-EQ-064`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-064); the energies in the checks are [`CCG-EQ-067`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-067), under the condition [`PTH-EQ-005`](../formulation/gradients/correlated-paths.md#pth-eq-005). [Design](../design/cc-gradients.md#paths).

### Basis

The gradient: the sources of [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md#cc-gradient), among them [Salter et al. (1989)](../references/bibliography.md#salter-1989), DOI 10.1063/1.456069, and [Watts et al. (1993)](../references/bibliography.md#watts-1993), DOI 10.1063/1.464480; masses and constants as [above](#harmonic-analysis).
Verification: [one row of a Hessian against second differences of energies, programs](../verification/cc-gradients.md#part-f-results).
