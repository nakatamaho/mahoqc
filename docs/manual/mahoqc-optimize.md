# `mahoqc-optimize`

Verified at M11

`mahoqc-optimize` finds a stationary point of the Hartree–Fock energy with
respect to the nuclear positions, or with `method.correlation` of a
correlated one: since M10 of the [second-order energy](#optimization-with-mp2),
`"mp2"`, since M11 of [CCSD and CCSD(T)](#optimization-with-cc), `"ccsd"` and
`"ccsd(t)"`. It runs the calculation of
[`mahoqc-scf`](mahoqc-scf.md) (RHF, UHF or ROHF, with DIIS, restart and
point-group symmetry) at the input geometry, computes the analytic gradient
of [`mahoqc-scf-gradient`](mahoqc-scf-gradient.md), with MP2 that of
[`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md), with coupled cluster that of
[`mahoqc-cc-gradient`](mahoqc-cc-gradient.md), and then moves the nuclei
by a quasi-Newton (BFGS) method with a trust region in Cartesian coordinates,
one SCF and one gradient per step, until the largest and RMS force and
displacement are at or below their thresholds. [Convergence is not a bound on
the error of the geometry](#limits-per-scalar-type). It is the executable of the
`optimization` module, added in milestone M5 (part C). Internal coordinates,
constraints and transition-state searches are not available; harmonic
frequencies for checking a minimum are available separately with
[`mahoqc-frequencies`](mahoqc-frequencies.md).

Design: [`docs/design/gradients.md`](../design/gradients.md#optimizer) (the
optimizer, its [clarifications](../design/gradients.md#part-c-clarifications),
the [provider interface](../design/gradients.md#provider), the
[rigid-motion vectors](../design/gradients.md#rigid-motion-vectors), the
[symmetry constraint](../design/gradients.md#symmetry-constraint), the
[executables](../design/gradients.md#executables) and the
[thresholds](../design/gradients.md#thresholds)); the SCF and the gradient are
those of [`mahoqc-scf`](mahoqc-scf.md) and
[`mahoqc-scf-gradient`](mahoqc-scf-gradient.md). Source:
[`apps/optimize/main.cpp`](../../apps/optimize/main.cpp),
[`apps/optimize/optimize.hpp`](../../apps/optimize/optimize.hpp), the shared
SCF driver ([`apps/common/scf_driver.hpp`](../../apps/common/scf_driver.hpp),
[`apps/common/scf_calculate.hpp`](../../apps/common/scf_calculate.hpp)), the
module [`optimization.hpp`](../../modules/optimization/include/mahoqc/optimization/optimization.hpp)
and the Hartree–Fock adapter
[`optimization_provider.hpp`](../../modules/scf_gradient/include/mahoqc/scf_gradient/optimization_provider.hpp).

**Status of MP2.** `method.correlation` was written in M10 part E by an AI agent (2026-12-29). The gradients that it uses are [accepted](mahoqc-mp2-gradient.md); the owner accepted the optimization itself on 2026-12-30. Final geometries of small molecules have been compared with [energies of 512 bits](../verification/mp2-gradients.md#part-e-step-3), and the gradients there with another program.
**Status of CCSD and CCSD(T).** Added in M11 part F by an AI agent (2026-12-31); reviewed and judged by AI agents; the owner accepted it on 2027-01-01. The gradients that it uses were tested against [differences of energies](../verification/cc-gradients.md#part-d-slopes); optimized geometries of HO2 (UHF and ROHF) and F2 (RHF) agree with [published ones](../verification/cc-gradients.md#part-f-published) within about one unit of the last printed digit, one of 14 numbers slightly above that limit. There is no comparison with another program.

<a id="usage"></a>
## Usage

```bash
mahoqc-optimize input.json > result.json
```

The input is a `mahoqc-scf` input, optionally with an `optimization` section
and the four force and displacement thresholds. The coefficients and
densities of the final SCF and the trajectory are always written to side-car
files in `output.directory`; keep `result.json` together with them. With `-`
the input is read from standard input, and then `output.prefix` is required
([Input document](input-document.md#invocation)).

<a id="input"></a>
## Input

`mahoqc-optimize` accepts the keys of `mahoqc-scf`, the section
`optimization` and four more thresholds, with `method.correlation` `"mp2"`
the keys marked **MP2**, and with `"ccsd"` or `"ccsd(t)"` those marked **CC**.
Otherwise these are unknown keys, whatever their values. Every key:

| Key | Type | Default | Allowed values and notes |
| --- | --- | --- | --- |
| `schema.name`, `schema.version` | string, integer | required | `mahoqc-input`, `2` |
| `system.geometry` (`unit`, `atoms` with `element` and `position`, or `file`) | object | required | The starting geometry, as on the [input document](input-document.md#geometry) page |
| `system.charge`, `system.multiplicity` | integer | required | RHF requires multiplicity 1 |
| `method.name` | string | required | `rhf`, `uhf`, `rohf` |
| `method.correlation` | string | `"none"` | `"none"`, `"mp2"`, `"ccsd"` or `"ccsd(t)"`, with each of the three methods: [optimization with MP2](#optimization-with-mp2), [with coupled cluster](#optimization-with-cc). Only this program and [`mahoqc-frequencies`](mahoqc-frequencies.md) know the key |
| `method.max_iterations` | integer | 200 | At least 2; the SCF iteration cap of every evaluation |
| `method.guess` | object | `{"kind": "core"}` | The guess of the first evaluation only ([Guess and restart](#guess-and-restart)) |
| `method.guess.kind` | string | required if object present | `core` (neither selector) or `restart` (exactly one); omit the object for core |
| `method.guess.file` | string | | With `restart`: a previous successful `mahoqc-scf` **or** `mahoqc-scf-gradient` output at the same geometry, absolute or relative to the input directory |
| `method.guess.record` | object | | With `restart`: the restart record (requires archived files) that an output echoes; exactly one of `file` and `record` |
| `basis.name` | string | one of `name`, `shells` is required | A basis-set name, as for [`mahoqc-integrals`](mahoqc-integrals.md#the-basis-section) |
| `basis.shells` | array | one of `name`, `shells` is required | Inline shells with `atom`, `angular_momentum`, `exponents`, `coefficients`, as for [`mahoqc-integrals`](mahoqc-integrals.md#the-basis-section); the shells move with their atoms |
| `basis.functions` | string | `spherical` | `cartesian` or `spherical`; `both` is refused |
| `symmetry.enabled` | Boolean | `true` | `false` optimizes without symmetry ([Symmetry behaviour](#symmetry-behaviour)) |
| `symmetry.point_group` | string | absent | Request invariance under a group and project the starting geometry onto it ([Symmetry](symmetry.md#requested-point-group)) |
| `symmetry.subgroup` | string or object | absent | Work in a subgroup of the detected group: a name (`C1`, `Cs`, `Ci`, `C2`, `C2v`, `C2h`, `D2`, `D2h`) or an object `{"generators": [i, ...]}` with the single key `generators` ([Symmetry](symmetry.md#subgroup-selection)) |
| `symmetry.occupations` | array | absent (aufbau) | Fixed counts per species: objects with `species`, `alpha`, `beta` ([Symmetry](symmetry.md#fixed-occupations)); applied at every geometry |
| `optimization` | object | all defaults | The optimizer settings below; refused by every other executable |
| `optimization.max_iterations` | integer | 100 | At least 1; the cap on energy-and-gradient evaluations, the first one and the rejected trial points included |
| `optimization.initial_trust_radius` | length: real `value`, string `unit` | 0.3 bohr | $\Delta_0$; positive, at most `max_trust_radius`; unit `bohr` or `angstrom` |
| `optimization.max_trust_radius` | length: real `value`, string `unit` | 1 bohr | $\Delta_{\max}$; positive; unit `bohr` or `angstrom` |
| `optimization.initial_hessian_scale` | quantity: real `value`, string `unit` | 0.5 `hartree_per_bohr_squared` | $k_0$ of the initial matrix $\mathsf B_0=k_0 I$; positive; the unit must be `hartree_per_bohr_squared` |
| `mp2` | object | all defaults | **MP2.** `mp2.frozen_core` and `mp2.memory_mib` |
| `mp2.frozen_core` | integer | 0 | **MP2.** Zero through the smaller spin population: this many lowest occupied orbitals of each spin are frozen, chosen again by their energies at every geometry |
| `mp2.memory_mib` | integer | 512 | **MP2.** 1 through 8796093022207 MiB, for [each phase](mahoqc-mp2-gradient.md#memory) of each evaluation apart |
| `mp2_gradient` | object | all defaults | **MP2.** `mp2_gradient.max_iterations` alone |
| `mp2_gradient.max_iterations` | integer | 200 | **MP2.** At least 1. Steps of the solver of the response equation in each evaluation |
| `mp2_gradient.density` | | | **Refused**, also as `{}`: density matrices belong to one geometry. Run [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md) at the final one |
| `cc` | object | all defaults | **CC.** The five keys below. `cc.model` is **refused**: `method.correlation` names the model |
| `cc.formulation` | string | `auto` | **CC.** `closed_shell` (RHF only), `spin_orbital` or `auto`, as for [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md#input) |
| `cc.frozen_core` | integer | 0 | **CC.** As `mp2.frozen_core` |
| `cc.max_iterations` | integer | 300 for `mpfr`, else 100 | **CC.** At least 2. Evaluations of the amplitudes, and as many again of the multipliers, at every geometry |
| `cc.diis_size` | integer | 8 | **CC.** 0 through 8, for both iterations |
| `cc.memory_mib` | integer | 512 | **CC.** 1 through 8796093022207 MiB, for [each phase](mahoqc-cc-gradient.md#memory) of each evaluation apart. The plan of the first evaluation is that of all |
| `cc_gradient` | object | all defaults | **CC.** `cc_gradient.max_iterations` alone |
| `cc_gradient.max_iterations` | integer | 200 | **CC.** At least 1. Steps of the solver of the response equation in each evaluation |
| `cc_gradient.density` | | | **Refused**, also as `{}`: density matrices belong to one geometry. Run [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md) at the final one |
| `numerics.scalar_type` | string | required | `binary32`, `binary64`, `binary128`, `mpfr` (as built) |
| `numerics.precision_bits` | integer | 256 | `mpfr` only; 256 to 65536 inclusive |
| `numerics.threads` | integer | 1 | [BLAS thread request and limits](input-document.md#numerics) |
| `numerics.thresholds.overlap_eigenvalue` | real | $64e$ | Overlap eigenvalues below it are dropped; the retained and dropped counts must stay the same at every geometry |
| `numerics.thresholds.energy_change` | real | $16e^{4/5}$ | SCF convergence of every evaluation, hartree |
| `numerics.thresholds.orbital_gradient` | real | $8e^{3/4}$ | SCF convergence of every evaluation, hartree; without correlation the floor of the force thresholds, with it see [noise and thresholds](#noise-with-mp2) |
| `numerics.thresholds.mp2_response` | real | $8e^{3/4}$ | **MP2.** Largest residual of the response equation, hartree. A larger value does not loosen anything: the smaller one of the request and the default is applied |
| `numerics.thresholds.cc_residual`, `numerics.thresholds.cc_multipliers` | real | $\max(8e^{3/4},32\,e\,n)$ | **CC.** Norms of the residuals of the amplitudes and of the multipliers, hartree, $n$ the number of retained orbitals. As the two next ones [never looser than the default](mahoqc-cc-gradient.md#thresholds) |
| `numerics.thresholds.cc_energy_change` | real | $16e^{4/5}$ | **CC.** Last change of the CCSD energy, hartree |
| `numerics.thresholds.cc_response` | real | $8e^{3/4}$ | **CC.** Largest residual of the response equation, hartree |
| `numerics.thresholds.symmetry_distance` | real | $16e^{3/4}L$ | Geometric tolerance of symmetry detection, bohr ([Symmetry](symmetry.md#detection-tolerance)); also used for the larger-group check |
| `numerics.thresholds.max_force` | real | $16e^{1/2}$ | $\tau_{F,\max}$: largest absolute component of the projected gradient, hartree per bohr; at least `orbital_gradient`, with a correlated energy instead at least the noise ([MP2](#noise-with-mp2), [coupled cluster](#noise-with-cc)) |
| `numerics.thresholds.rms_force` | real | $8e^{1/2}$ | $\tau_{F,\mathrm{rms}}$: RMS of the projected gradient over $3N$ components, hartree per bohr; the same floor |
| `numerics.thresholds.max_displacement` | real | $64e^{1/2}$ | $\tau_{D,\max}$: largest absolute component of the predicted next step, bohr |
| `numerics.thresholds.rms_displacement` | real | $32e^{1/2}$ | $\tau_{D,\mathrm{rms}}$: RMS of the predicted next step, bohr |
| `output.directory`, `output.prefix`, `output.inline_limit` | string, string, integer | `.`, plain input stem (none on stdin), 1024 | As on the [input document](input-document.md#output) page; coefficients, densities and the trajectory are side-cars whatever the inline limit |

Here $e = 2^{1-p}$ is the spacing of the working type at one ($p$ the precision
in bits), $L$ the radius of the centered molecule and $N$ the number of
atoms. The quantities `optimization.<name>.value` and
`optimization.<name>.unit` are the two members of each quantity object; the
value is a JSON number or a string holding one. The default thresholds per
type:

| Type ($p$) | `max_force` | `rms_force` | `max_displacement` | `rms_displacement` |
| --- | ---: | ---: | ---: | ---: |
| `binary32` (24) | 5.52e-3 | 2.76e-3 | 2.21e-2 | 1.10e-2 |
| `binary64` (53) | 2.38e-7 | 1.19e-7 | 9.54e-7 | 4.77e-7 |
| `binary128` (113) | 2.22e-16 | 1.11e-16 | 8.88e-16 | 4.44e-16 |
| `mpfr` (256) | 6.65e-38 | 3.32e-38 | 2.66e-37 | 1.33e-37 |

Without correlation a force threshold given below `orbital_gradient` is refused, because a force
test below the noise of the gradient cannot be met reliably; a default force
threshold below a raised `orbital_gradient` is raised to it. With MP2 the
[noise](#noise-with-mp2) takes its place in both rules, and a raised
`orbital_gradient` does not raise it: the SCF then stops earlier, but the noise
counts at most the default. With coupled cluster the same holds, the
[noise](#noise-with-cc) has more terms, and the rules are applied before the
first SCF and once more after it. Every threshold
must be a positive finite real. The displacement thresholds have no floor: a
displacement threshold below what the scalar type can resolve near the
minimum is accepted, and the run can end in `not_converged` when the
evaluation cap is exhausted (observed in binary64 with `"max_displacement":
"1e-300"`: 100 evaluations, `Geometry optimization did not converge in 100
evaluations: ...`). `gradient_symmetry` and `energy_resolution`
are **not** input keys: they are derived and reported in the output
`thresholds` ([Output](#output)); like `finite_difference_step` they are
refused with `Unknown key`.

The minimal input is that of `mahoqc-scf`, for example RHF water in STO-3G
with the geometry file of the [water optimization sample](../../samples/M000005/opt-rhf-water-sto3g/README.md):

```json
{
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"geometry": {"file": "water.xyz"}, "charge": 0, "multiplicity": 1},
  "basis": {"name": "sto-3g"},
  "method": {"name": "rhf"},
  "numerics": {"scalar_type": "binary64"}
}
```

An `optimization` section with every member:

```json
"optimization": {
  "max_iterations": 50,
  "initial_trust_radius": {"value": "0.1", "unit": "angstrom"},
  "max_trust_radius": {"value": "0.5", "unit": "bohr"},
  "initial_hessian_scale": {"value": "1", "unit": "hartree_per_bohr_squared"}
}
```

<a id="guess-and-restart"></a>
### Guess and restart

The guess and restart rules of the **first** evaluation are those of
[`mahoqc-scf-gradient`](mahoqc-scf-gradient.md#guess-and-restart): the
restart source is a successful version-3 output of `mahoqc-scf` or of
`mahoqc-scf-gradient` at the same geometry (and basis, method, spin and
scalar type), given by `file` or as a `record`. See the [SCF archive,
occupied-copy checks and directory example](mahoqc-scf.md#restart-archive): replay needs the archived
coefficients and a fresh prefix. Loading errors report `method.guess.file`
or `method.guess.record`, not a nested key.

| Record part | Parent, object or source | Members |
| --- | --- | --- |
| `method.guess.record` | `method.guess` | `method`, `symmetry`, `atoms`, `n_alpha`, `n_beta`, `scalar_type`, `basis`, `inline_shells`, `orbitals` |
| `method.guess.record.atoms[i]` | `atoms` | `atomic_number`, `position` |
| `method.guess.record.atoms[i].position` | `position` | `unit`, `shape`, `values` and the optional `complex` of an inline quantity, in bohr; a side-car description (`file`, `element_type`, `precision_bits`, `byte_order`, `symmetry`, `sha256`) is refused |
| `method.guess.record.orbitals.<spin>` | `orbitals.<spin>` | `occupations`, `coefficients` (`<spin>` is `spatial`, or `alpha` and `beta`) |
| `method.guess.record.orbitals.<spin>.coefficients` | `coefficients` | `unit`, `shape`, `file`, `element_type`, `precision_bits`, `complex`, `byte_order`, `symmetry`, `sha256` (a side-car description); the inline form with `values` is refused |
| `method.guess.record.symmetry` | `results.symmetry` | The members of [`results.symmetry`](mahoqc-scf.md#symmetry-results) and the restart context; `{"enabled": false}` with symmetry off |

Neither optimization nor frequency output is a restart source. The optimizer
reports `results.final_scf` at the final geometry, but both the original
restart file and the echoed guess record describe the **initial** geometry.
If only the positions differ, reusing either gives `invalid_input` at the
selected source (`Restart atom position differs`). The BFGS matrix cannot
be restarted either.

To continue, set `system.geometry` to `results.final_geometry` in a new run.
Keep the basis, method name and compatible controls. Omit `method.guess` for
core or supply a compatible SCF or SCF-gradient restart at the new geometry
with matching scalar and symmetry context. Choose a fresh `output.prefix`
to avoid overwriting matrices, trajectory and archived coefficients.

Every later evaluation starts from the converged occupied orbitals of the
point the step starts from, projected into the new retained space and
orthonormalized again (for ROHF the closed shells first, then the open
shells; with symmetry their species labels are kept). This is internal; it
needs no input. A new `mahoqc-scf` run at the same geometry starts from the core
Hamiltonian and can end in [a higher state](mahoqc-scf.md#higher-state).

<a id="validation-order"></a>
### Validation order

1. The common envelope (top-level keys, threshold names and section types
   checked early), `system`, `method`, symmetry, nuclear energy (58 nuclei
   maximum in binary32), `basis` and the integrals, as
   for [`mahoqc-scf`](mahoqc-scf.md#validation-order).
2. With MP2 `mp2`, `mp2_gradient`, then `mp2_response`, as for
   [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md#warnings-errors-and-exit-status)
   (`method.correlation` itself is checked with the keys of `method`). With
   coupled cluster `cc`, `cc_gradient` and the four `cc_` thresholds, as for
   [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md#warnings-errors-and-exit-status).
   The `optimization` section (unknown member, `max_iterations`, the radii,
   their order, the Hessian scale) and the four thresholds with their floor.
3. The first SCF: overlap reduction, symmetry adaptation and restart checks,
   iterations; then its gradient (with the checks of
   [`mahoqc-scf-gradient`](mahoqc-scf-gradient.md#validation-order)), with MP2
   reference, memory, energy, densities, response and gradient of
   `mahoqc-mp2-gradient`; with coupled cluster first the
   [floor of the forces](#noise-with-cc) once more, then the calculation of
   `mahoqc-cc-gradient`.
4. The optimization steps, each with one SCF and one gradient; with a
   correlated energy the exchange of frozen and active orbitals is tested
   between memory and energy.
5. Publishing any restart copies, then final SCF matrices and the trajectory.

Every validation or calculation failure leaves no results and no new
side-cars (including restart archives). This includes an
exhausted evaluation cap: the message reports the current accepted point's
forces and newly predicted step, not a rejected trial row's measures.
After rejection the accepted geometry is unchanged. No geometry is written.

<a id="output"></a>
## Output

`provenance.program` is `mahoqc-optimize`. The `input` echo is the input with
its defaults: the whole `optimization` section (written even when absent)
and the four thresholds in `numerics.thresholds`. With MP2 it also has both
members of `mp2`, `mp2_gradient` with `max_iterations`, and `mp2_response`,
with coupled cluster `cc` without `model`, `cc_gradient` with `max_iterations`
and the four `cc_` thresholds;
`correlation` stands in it if it was given, also as `"none"`. The echo is an
input of the same program and gives the same results. A [distance override](outputs.md#the-output-document)
is echoed only if given. The top-level `thresholds`
record holds, in this order, `overlap_eigenvalue`, `energy_change`,
`orbital_gradient`, `symmetry_distance`, `symmetry_arithmetic`, `max_force`,
`rms_force`, `max_displacement`, `rms_displacement`, then:

- `gradient_symmetry`: the gate $\tau_{\mathrm{sym}}$ of the
  [`mahoqc-scf-gradient`](mahoqc-scf-gradient.md#output) page, at the final
  evaluation, hartree per bohr;
- `energy_resolution`: $\varepsilon_E = 16 e \max(1, S)$ with
  $S = \lvert E_1\rvert + \lvert E_2\rvert + E_{\mathrm{nuc}}$, the members
  `one_electron`, `two_electron` and `nuclear_repulsion` of `final_energy`,
  hartree ([below](#trust-region-bfgs-optimization)).

With MP2 the thresholds of [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md#output)
stand before `energy_resolution`: those of `mahoqc-mp2`, `gradient_symmetry` of
the total, `mp2_response`, `mp2_response_resolution` and `mp2_density`, all of
the final point; then `gradient_noise`, hartree per bohr. The scale $S$ of
`energy_resolution` contains the magnitudes of the correlation energies and of
the terms of the correction too.
With coupled cluster `cc_residual` and `cc_energy_change` stand before
`max_force`, and after `rms_displacement` the other thresholds of
[`mahoqc-cc-gradient`](mahoqc-cc-gradient.md#output) in their order, then
`gradient_noise` and `energy_resolution`, whose $S$ contains the magnitudes of
the parts of the correlation energy and of the terms of both corrections.

`results`, members in this order:

| Member | Content |
| --- | --- |
| `iterations` | One row per evaluation ([below](#iteration-rows)) |
| `final_geometry` | The last accepted geometry, inline, `{"unit": "bohr", "atoms": [{"element", "position"}, ...]}`, atoms in input order, in the frame of the input (of the projected starting geometry with symmetry enabled) |
| `final_energy` | `total`, `one_electron`, `two_electron`, `nuclear_repulsion` in hartree at the final geometry, as `energy` of `mahoqc-scf`: **with MP2 too the energies of the determinant**. With MP2 then `mp2_total`, the number that `mahoqc-mp2` prints, and `mp2_corrected`, the energy of the last accepted row ([two energies](#two-energies)); with coupled cluster `cc_total`, the energy of the model, and `cc_corrected` |
| `final_gradient` | Inline quantity in `hartree_per_bohr`, shape `[3, atom_count]`, direction fastest: the raw gradient at the final geometry, as `gradient` of `mahoqc-scf-gradient`; with a correlated energy that of the total |
| `symmetry` | The symmetry record of the first evaluation (the members of [`results.symmetry`](mahoqc-scf.md#symmetry-results); its `occupations` are those of the first determinant), followed by `kept_group` (the working group kept for the whole run, `null` with symmetry disabled) and `larger_group_detected` (the name of a strictly larger group found at the final geometry, or `null`) |
| `final_mp2` | With MP2: [`mp2`](mahoqc-mp2.md#output) of `mahoqc-mp2` at the final geometry |
| `final_mp2_gradient` | With MP2: [`mp2_gradient`](mahoqc-mp2-gradient.md#output) of `mahoqc-mp2-gradient` with order one, among it the flags of the response and the natural occupations at the final geometry, and `gradient_terms` as its last member. `density.frame` names the coefficients in `final_scf` |
| `final_cc`, `final_cc_gradient` | With coupled cluster in their place: [`cc`](mahoqc-cc.md#output) and [`cc_gradient`](mahoqc-cc-gradient.md#output) of `mahoqc-cc-gradient` with order one, `gradient_terms` again the last member of the second |
| `final_scf` | The `mahoqc-scf` results of the final SCF without `symmetry`: `energy`, `orbitals`, `densities`, `spin_squared` (UHF, ROHF), `electron_counts`, `iterations`, `orthogonalization`, `basis` |
| `trajectory` | Side-car, `bohr`, shape `[3, atom_count, accepted_count]`, quantity name `trajectory`: every accepted geometry in order, the first being the starting geometry |

The side-car files are `<prefix>.coefficients_spatial` (RHF, ROHF) or
`<prefix>.coefficients_alpha` and `<prefix>.coefficients_beta` (UHF),
`<prefix>.density_total`, for UHF and ROHF `<prefix>.density_alpha` and
`<prefix>.density_beta` (all at the final geometry), the `guess_coefficients_*`
copies of a restart, and `<prefix>.trajectory`, each with `.bin` (`.txt` for
`mpfr`). The format is described on the [Outputs](outputs.md#side-car-files)
page.

<a id="symmetry-results"></a>
### `results.symmetry`

The symmetry record of `mahoqc-scf` for the first evaluation, member for
member; its meaning is given on the [`mahoqc-scf`](mahoqc-scf.md#symmetry-results)
page, including null and absent fields. The [restart archive](mahoqc-scf.md#restart-archive)
is different. Members in order, when present:
`detected_group`, `requested_group` (only with `symmetry.point_group`),
`higher_symmetry_unresolved` (diagnostic, only when present), `enabled`,
`geometry_used`, `center`, `axes`, `symmetrized_geometry`, `displacements`,
`max_displacement`, `detected`, `working_group`, `working`, `working_axes`,
`selection`, `descent` (only after a descent), `species`, `blocks`,
`constrained`, `occupations`, then the two members of `mahoqc-optimize`,
`kept_group` and `larger_group_detected`.

<a id="iteration-rows"></a>
### `results.iterations`

| Member | Content |
| --- | --- |
| `iteration` | The evaluation number, from 1 |
| `energy` | Total energy at the evaluated point, hartree. With a correlated energy $E_{\mathrm{rc}}$, the energy that goes with the gradient |
| `energy_change` | Its difference to the current accepted point, hartree; `null` in row 1 |
| `max_force`, `rms_force` | Largest absolute component and RMS (over $3N$ components) of the projected gradient, hartree per bohr |
| `max_displacement`, `rms_displacement` | The same for the step, bohr |
| `trust_radius` | The trust radius after the decision of this row, bohr |
| `ratio` | Actual over predicted energy change, `dimensionless`; `null` in row 1 and for an unresolved trial ($\lvert\Delta m\rvert\le\varepsilon_E(\mathrm{start})$, not the reported final resolution) |
| `accepted` | Whether the point became the current point (row 1 is accepted) |
| `hessian_update` | `none` (row 1), `bfgs` or `skipped` (the curvature condition failed) |
| `scf_iterations` | SCF iterations of this evaluation |
| `symmetry_defect` | The gradient covariance defect of the evaluation, hartree per bohr; `null` with symmetry disabled |
| `branch_overlap` | The smallest singular value of the overlap between the occupied orbitals found and those carried from the start point, `dimensionless`; `null` in row 1 |
| `mp2` or `cc` | With a correlated energy, [below](#rows-with-mp2) |

<a id="rows-with-mp2"></a>
Members of `mp2` in a row, energies and residuals in hartree:

| Member | Content |
| --- | --- |
| `scf_total` | Energy of the determinant |
| `total` | $E_{\mathrm{HF}}+E^{(2)}$, the number of `mahoqc-mp2` at this point |
| `energy_correction` | `energy` minus `total`, formed directly |
| `response_iterations`, `response_residual` | Steps of the solver, largest element of the remainder |
| `negative_curvature_observed`, `near_singular_observed` | [Observations](mahoqc-mp2-gradient.md#stability-and-the-response) at this point; `false` means that nothing was seen |
| `frozen_active_mixing` | `alpha` and `beta`, `dimensionless`: how far frozen and active orbitals mixed since the start of the step, from 0 to 1 ([meaning](#exchange-of-frozen-orbitals)). Equal for RHF; `null` in row 1 and for a spin without frozen or without active occupied orbitals |

<a id="rows-with-cc"></a>
`cc` has the same members, `total` being the energy of the model and `energy_correction` that of [amplitudes and orbitals](mahoqc-cc-gradient.md#two-energies) together, and besides:

| Member | Content |
| --- | --- |
| `ccsd_total` | CCSD energy, hartree, also for `"ccsd(t)"` |
| `amplitude_iterations`, `amplitude_residual` | Evaluations; norm of the residual, formed once more, hartree |
| `multiplier_iterations`, `multiplier_residual` | Evaluations; norm of the last one, hartree, `null` without an excitation |
| `norms` | `amplitude_singles`, `amplitude_doubles`, `multiplier_singles`, `multiplier_doubles`, over unique spin-orbital elements. A jump from row to row is a [sign of another solution](#cc-another-solution) |

For row 1 and every accepted row the four measures are those of the
convergence test at the new current point: the projected gradient there and
the step that the optimizer would take next. For a rejected row they are the
gradient of the trial point (projected as at the current point) and the
rejected step.

<a id="symmetry-behaviour"></a>
### Symmetry behaviour

- **Enabled (default).** The starting geometry is projected onto the
  detected (or requested) group, as in `mahoqc-scf`. That working group and
  its action are kept for the whole run: every gradient is projected onto the
  totally symmetric displacements, every step lies among them, every new
  geometry is projected again at the same action, and every SCF uses the same
  group (a descent of the first evaluation is carried forward). A step that
  breaks the symmetry therefore cannot occur. The covariance defect of every
  gradient is checked against `gradient_symmetry` as in
  `mahoqc-scf-gradient`. The result is a stationary point within the
  symmetric subspace, which need not be a minimum of the full surface; the
  run warns for a non-C1 working group with a nonempty search space.
  To search for a broken-symmetry structure, disable
  symmetry or request a subgroup.
- **Disabled.** The input geometry is used and moved freely; no defect is
  computed.

With symmetry on, later trials are checked against the initially detected
parent, not just the working subgroup. A strictly larger group can trigger
a warning even on rejection or with default `symmetry_distance`. The working
group stays fixed. Only detection at the final point can populate
`larger_group_detected`; a warning alone does not imply a non-null value.

<a id="warnings-errors-and-exit-status"></a>
## Warnings, errors and exit status

Off-mode `Symmetry detection failed: <reason>` comes first if applicable.
Provider messages follow in evaluation order, retaining each distinct string
once: [gradient notices](mahoqc-scf-gradient.md#warnings-errors-and-exit-status)
at the first point and every trial, then on later trials the energy tie
(`Alternative whole-copy occupations at an energy tie`), larger-group and
branch notices as applicable, including rejected trials. Next comes the
symmetric-optimization warning, then **without global deduplication** the
[`mahoqc-scf` warnings](mahoqc-scf.md#warnings-errors-and-exit-status) of the
final SCF (`Constrained SCF excludes spatially broken branches; stability was
not tested`, `Partial multiplet: symmetry descent to <group>`,
`Alternative whole-copy occupations at an energy tie`,
`Dropped <n> overlap modes`).

| Warning | When |
| --- | --- |
| `Branch overlap <v> below 1/sqrt(2) at evaluation <k>: the electronic state may have changed branch` | The occupied orbitals found at evaluation $k$ kept less than half the weight of some carried occupied direction |
| `Larger point group <group> detected during the optimization; the run keeps <working>` | Detection at a later geometry found a strictly larger group ([Symmetry behaviour](#symmetry-behaviour)) |
| With MP2: `stability of the RHF solution was not tested`, `UHF` likewise; for ROHF the two texts of [`mahoqc-mp2`](mahoqc-mp2.md#warnings-errors-and-exit-status) | Always, once |
| With MP2: `Negative curvature was observed in the response equation at one or more evaluations. Inspect the flags of the final or reference point separately; optimization lists the flags by row and frequencies counts the observations at displaced points. Stability was not tested.` | Observed at any evaluation, a refused trial included ([meaning](#observations-along-a-path)) |
| With MP2: `The response appears nearly singular at one or more evaluations. Relaxed density matrices and natural occupations may be nonunique or inaccurate there. A small residual does not establish the accuracy of the forces.` | The same |
| With coupled cluster: the text on stability for each method, the two on observations, and for UHF and ROHF that of [`mahoqc-cc`](mahoqc-cc.md#warnings-errors-and-exit-status) on the spin | As with MP2; the last one always, once |
| With coupled cluster: `The coupled-cluster solution was reached from zero amplitudes at every evaluation; no check identifies it among several solutions or shows that all evaluations follow the same one.` | **Always**, once for the run ([meaning](#cc-another-solution)) |
| `Symmetric optimization: the result is a stationary point within the symmetric subspace; check its minimum character with frequencies` | Symmetry enabled with a working group other than C1 and at least one search direction (not for a single atom, which has none) |

Errors exit 1 without results. Late I/O failure can leave complete files
or replace earlier ones; see [recovery advice](outputs.md#side-car-files).
Once the molecule
has been validated, every message begins with `Detected group: <group>; `, as
for `mahoqc-scf`; the errors of the common envelope come before that and have
no prefix. The errors of [`mahoqc-scf`](mahoqc-scf.md#warnings-errors-and-exit-status)
and [`mahoqc-scf-gradient`](mahoqc-scf-gradient.md#warnings-errors-and-exit-status)
apply, with the program name in the messages that name it. Only a provider error at an
evaluation after the first is prefixed with `Evaluation <k> (trial point
from evaluation <j>): `; the SCF nonconvergence and the gradient errors of the
first evaluation with `Evaluation 1 (initial point): `.

| Condition | Kind | Location | Message (after the prefixes) |
| --- | --- | --- | --- |
| Not exactly one argument | `invalid_input` | `null` | `usage: mahoqc-optimize <input.json>, or mahoqc-optimize - to read the input from standard input` |
| `optimization` not an object (envelope, no group prefix) | `invalid_input` | `optimization` | `Expected an object, found <kind>`, e.g. `Expected an object, found an array` |
| Unknown key in `optimization`, or a section `frequencies` | `invalid_input` | `optimization.<key>`, `frequencies` | `Unknown key "<key>"` |
| `max_iterations` below 1 | `invalid_input` | `optimization.max_iterations` | `Expected at least 1` |
| Radius unit other than `bohr`, `angstrom` | `invalid_input` | `optimization.<radius>.unit` | `Unknown length unit "<u>"; the units are angstrom and bohr` |
| Radius not positive and finite | `invalid_input` | `optimization.<radius>.value` | `Expected a positive finite length` |
| `initial_trust_radius` above `max_trust_radius` | `invalid_input` | `optimization.initial_trust_radius` | `The initial trust radius exceeds max_trust_radius` |
| Hessian scale unit or value | `invalid_input` | `optimization.initial_hessian_scale.unit` or `.value` | `Expected the unit hartree_per_bohr_squared`, `Expected a positive finite value` |
| Without correlation: force threshold below `orbital_gradient` | `invalid_input` | `numerics.thresholds.max_force` or `rms_force` | `The force threshold is below the orbital-gradient threshold <value>` |
| `method.correlation` | `invalid_input` | `method.correlation` | `Expected none, mp2, ccsd or ccsd(t)`, or `Expected a string, found <kind>` |
| MP2: a wrong value or an unknown key in `mp2` or `mp2_gradient`, a wrong `mp2_response` | `invalid_input` | At the key | As for [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md#warnings-errors-and-exit-status) |
| MP2: `mp2_gradient.density` given | `invalid_input` | `mp2_gradient.density` | `Density matrices belong to one geometry; mahoqc-mp2-gradient gives them` |
| MP2: force threshold below the noise | `invalid_input` | `numerics.thresholds.max_force` or `rms_force` | `The force threshold is below the gradient noise <value>` |
| MP2, at any evaluation: memory, core, energy, densities, response, gradient | As for `mahoqc-mp2-gradient` | As there, for example `mp2.memory_mib`, `mp2.frozen_core`, `null` | Its texts after the prefix of the evaluation, the first one included |
| MP2: frozen and active orbitals changed places in a step | `numerical_failure` | `null` | `Frozen and active orbitals of spin <alpha or beta> were exchanged (overlap <v> above 1/sqrt(2))` ([what to do](#exchange-of-frozen-orbitals)) |
| MP2: magnitudes of the energy beyond the range of the type | `numerical_failure` | `null` | `MP2 path: nonfinite scale of the energy` |
| Coupled cluster: a [complex scalar type](input-document.md#complex-types) | `unsupported` | `numerics.scalar_type` | `Coupled cluster requires real orbitals` |
| Coupled cluster: `cc.model` or `cc_gradient.density` given | `invalid_input` | `cc.model`, `cc_gradient.density` | `method.correlation names the model`; `Density matrices belong to one geometry; mahoqc-cc-gradient gives them` |
| Coupled cluster: a wrong value or an unknown key in `cc` or `cc_gradient`, a wrong `cc_` threshold | `invalid_input` | At the key | As for [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md#warnings-errors-and-exit-status) |
| Coupled cluster: force threshold below the noise, before the first SCF or directly after it | `invalid_input` | `numerics.thresholds.max_force` or `rms_force` | As with MP2, without a prefix of the evaluation |
| Coupled cluster, at any evaluation: memory, core, amplitudes, multipliers, response, checks, gradient | As for `mahoqc-cc-gradient` | As there, for example `cc.memory_mib`, `cc.frozen_core`, `null` | Its texts after the prefix of the evaluation |
| Coupled cluster: exchange, magnitudes beyond the range | `numerical_failure` | `null` | As with MP2, the second one with `CC path:` |
| Restart source not a successful output of `mahoqc-scf` or `mahoqc-scf-gradient` (an optimize output included) | `invalid_input` | `method.guess.file` | `Restart source is not a successful version-3 mahoqc-scf or mahoqc-scf-gradient document` |
| SCF nonconvergence at any evaluation | `not_converged` | `null` | `SCF did not converge after <n> iterations: ...` with the evaluation prefix |
| Evaluation cap exhausted | `not_converged` | `null` | `Geometry optimization did not converge in <n> evaluations: max_force=<f> rms_force=<f> max_displacement=<d> rms_displacement=<d>` (`1 evaluation` when the cap is 1) |
| Empty shells on neutral He RHF, before reduction | `invalid_input` | `null` | `Invalid RHF problem or options` |
| Insufficient initial rank of a nonempty basis, including zero | `invalid_input` | `basis` | `Retained overlap rank <r>; required count <n>` |
| Retained rank changed at a later evaluation, including zero or nonzero below occupancy, before carrying or solving | `numerical_failure` | `null` | `The retained overlap rank changed from <r> (<d> dropped) at the first evaluation to <r'> (<d'> dropped); the energy surface is discontinuous there (GRD-AS-002)` |
| [Nearly dependent basis](mahoqc-scf.md#nearly-dependent-bases) at any evaluation: atoms that come closer can cause it | `numerical_failure` | `null` | As for `mahoqc-scf`, with the evaluation prefix after the first |
| Carried orbitals lose rank at a new geometry | `numerical_failure` | `null` | `The carried occupied orbitals lose rank at the new geometry (smallest metric eigenvalue <v>)` |
| SCF descent requested at a later geometry (symmetry enabled) | `numerical_failure` | `null` | `The SCF at this geometry requests a symmetry descent; the working group is fixed for the optimization` |
| Nuclear gradient term or accumulator overflow despite finite energy | `invalid_input` | `system.geometry` | `The nuclear repulsion gradient exceeds the range of <type>` |
| Derivative integral range | `numerical_failure` | `basis.name` or `basis.shells[i]` | As for `mahoqc-scf-gradient` |
| Nonfinite rigid residual or computed symmetry defect | `numerical_failure` | `null` | `Nonfinite rigid-motion vector` or `Nonfinite gradient symmetry defect` |
| Enabled gradient symmetry defect above its gate; gap failure | `numerical_failure` | `null` | As for `mahoqc-scf-gradient` |
| Trust radius below `max_displacement`/16 while the force tests fail | `numerical_failure` | `null` | `Trust radius collapsed to <r> bohr at evaluation <k> while the force tests fail: the energy and the gradient are inconsistent at resolvable step lengths` |
| Two nuclei coincide after a step | `numerical_failure` | `null` | `Nuclei <i> and <j> coincide after the step from evaluation <k>` |
| Nonfinite energy, gradient or model quantity; nonpositive model curvature | `numerical_failure` | `null` | e.g. `Nonfinite energy or gradient at evaluation <k>`, `Nonpositive reduced Hessian approximation (eigenvalue <v>)` |
| Side-car creation, write or rename failed (including a missing or unwritable directory) | `io_failure` | `output.directory` | See [publication messages](outputs.md#side-car-files) |

Observed with the water input above in binary64: `"optimization":
{"max_iterations": 2}` gives `not_converged`, `Detected group: C2v; Geometry
optimization did not converge in 2 evaluations: max_force=5.7984367498711276e-02
rms_force=2.5671211531032363e-02 max_displacement=2.9673696713574265e-02
rms_displacement=1.2835605765516182e-02`; `"max_force": "1e-12"` gives
`invalid_input` at `numerics.thresholds.max_force`, `Detected group: C2v; The
force threshold is below the orbital-gradient threshold
1.455191522836688e-11`; `"max_iterations": 2` in `method` gives `Detected
group: C2v; Evaluation 1 (initial point): SCF did not converge after 2
iterations: ...`; `"optimization": {"max_iterations": 1}` gives `Detected
group: C2v; Geometry optimization did not converge in 1 evaluation:
max_force=5.7984367498711276e-02 ...`; `"optimization": []` gives
`invalid_input` at `optimization`, `Expected an object, found an array`. A
single atom (Li, UHF, symmetry enabled, group O(3)) converges at row 1 with
the only warning `Constrained SCF excludes spatially broken branches;
stability was not tested`. `mahoqc-scf` and `mahoqc-scf-gradient` refuse an
`optimization` section and the four new thresholds with `Unknown key`.

<a id="limits-per-scalar-type"></a>
## Limits per scalar type

**Convergence is not a bound on geometry error.** Small forces and a small
**predicted next step** can leave a large displacement if the model curvature
is poor. In the synthetic triangle with a $10^{-3}$ hartree/bohr² spring
between atoms 0 and 2, binary32 defaults stop after 7 evaluations with about
**0.52 bohr absolute bond-length error**. The convergence tests apply at the
starting geometry too, and no warning is given, since steps can span all
directions without establishing accurate soft curvature ([C19](../design/gradients.md#c19)). To check sensitivity, reoptimize
[from the final geometry with a fresh prefix and compatible guess](#guess-and-restart).
Use tighter attainable force and displacement thresholds
(keep both force thresholds at or above `orbital_gradient`, with a correlated
energy the noise, [MP2](#noise-with-mp2) or [coupled cluster](#noise-with-cc)) or higher precision,
then compare geometries. [Harmonic frequencies](mahoqc-frequencies.md)
assess local curvature and minimum character near stationarity, not distance
to a minimum. Separately, a [symmetry restriction](#symmetry-behaviour) can
hide a downhill direction outside the symmetric subspace.

All four types use Cartesian coordinates and real orbitals, one SCF and
analytic gradient per evaluation and the full $K^4$ ERI tensor in memory.
The historic [part C runs](../verification/gradients.md#part-c-implementation-record)
took 11 evaluations for C2v water and 13 for distorted water in binary128;
MPFR water took 38–73 s (Release, loaded host). These are not measurements
of the separate XYZ example below.

Relative to the default SCF orbital-gradient threshold, the default maximum
and RMS force thresholds are respectively $2e^{-1/4}$ and $e^{-1/4}$
(RMS about 53.8 in binary32). Defaults raised to meet a user-selected floor
can equal it. Late predicted changes are often unresolved at the step-start scale,
and those steps are then accepted or rejected on the gradient alone.

<a id="examples"></a>
## Examples

Compare the [symmetric water sample](../../samples/M000005/opt-rhf-water-sto3g/README.md)
with [UHF OH without symmetry](../../samples/M000005/opt-uhf-oh-off/README.md).
With MP2 there is [water with a frozen core](../../samples/M000010/mp2-opt-water/README.md),
whose end is the input of the [frequency sample](../../samples/M000010/mp2-freq-water/README.md),
and with CCSD(T) [the same pair](../../samples/M000011/cc-opt-water/README.md).
The [M5](../../regressions/M000005/README.md), [M10](../../regressions/M000010/README.md#gradients) and [M11 regressions](../../regressions/M000011/README.md) compare the final
energy, gradient and coordinates, not the sequence of accepted steps.
See also the [independent stationarity checks](../verification/gradients.md#black-box-comparison-plan).

RHF water/STO-3G with the input of the [Input](#input) section, binary64,
symmetry enabled (the default):

```text
row  energy (hartree)     max_force   trust_radius  ratio    accepted
1    -74.96331912285153   5.80e-02    0.3                    true
2    -74.96154583386566   6.51e-02    0.0385        -0.299   false
3    -74.96538477547176   2.46e-02    0.0770         0.958   true
...
9    -74.96590121729886   9.95e-09    0.0770                  true
final_geometry   O ( 6.1e-17, 0, -0.06056353021787231 )
                 H (  1.4325648182200021, 0, 1.1409286113625907 )
                 H ( -1.4325648182200021, 0, 1.1409286113625912 )
symmetry.kept_group  C2v
warnings  Symmetric optimization: the result is a stationary point within
          the symmetric subspace; check its minimum character with frequencies
          Constrained SCF excludes spatially broken branches; stability was not tested
side-cars input.coefficients_spatial.bin, input.density_total.bin,
          input.trajectory.bin (shape [3, 3, 8])
```

The first trial overshoots inside the 0.3 bohr radius and is rejected.
Its length is about 0.154 bohr, so the radius shrinks to about 0.0385 bohr.
In row 9 the predicted change has magnitude about $5\times10^{-13}$ hartree,
below the step-start resolution (about $6.0\times10^{-13}$ hartree, similar
to the final reported value), so `ratio` is null and
the step is accepted on the gradient. The O–H distance is 1.8697 bohr
(0.9894 Å) and the angle 100.0°. The same input in binary32 stops after 4
evaluations at $E=-74.96589$ hartree, in binary128 after 13 at
$-74.9659012172988257225794540906709143$, in `mpfr` after 18.
With `symmetry.enabled` false the binary64 energy agrees within $10^{-13}$
hartree and there are no warnings.

These numbers are illustrations, not reference values. The reference of the
tests is the oracle bond length of H2 in
[`optimization-references.json`](../../apps/optimize/tests/optimization-references.json),
generated by [`optimization-test-values.py`](../../tools/reference/optimization-test-values.py).

<a id="trust-region-bfgs-optimization"></a>
## Trust-region BFGS optimization

### Details

At the current geometry the gradient is projected onto the search subspace
([below](#search-subspace-rigid-motions-and-symmetry)). A quadratic model with
the matrix $\mathsf B$ (initially $k_0 I$) gives the step: the Newton step if
it lies within the trust radius $\Delta$, otherwise the step of the
constrained model minimum on the sphere $\lVert\mathsf p\rVert=\Delta$, found
by bisection on its multiplier. After the SCF and gradient at the trial
point, the ratio $\rho$ of actual to predicted energy change $\Delta m$ decides
only for resolved trials. Row 1 has no trial and its `ratio` is `null`:

| Condition | Decision |
| --- | --- |
| $\lvert\Delta m\rvert\le\varepsilon_E(\mathrm{start})$ (predicted change unresolved) | Accept only if the new projected gradient has a nonpositive component along the step or does not grow in norm; otherwise reject and set $\Delta$ to a quarter of the step; `ratio` null; the radius is otherwise unchanged |
| $\rho \le 0$ | Reject; $\Delta \leftarrow \lVert\mathsf p\rVert/4$ |
| $0 < \rho < 1/4$ | Accept; $\Delta \leftarrow \lVert\mathsf p\rVert/4$ |
| $\rho > 3/4$ and $\lVert\mathsf p\rVert \ge 0.9\Delta$ | Accept; $\Delta \leftarrow \min(2\Delta, \Delta_{\max})$ |
| otherwise | Accept; radius unchanged |

After every trial point, accepted or rejected, $\mathsf B$ receives the BFGS
update from the actual geometry and gradient differences, both reduced in
the old coordinates, when the curvature
condition $\mathsf y^{T}\mathsf s > e^{1/2}\lVert\mathsf y\rVert\lVert\mathsf s\rVert$
holds (`hessian_update` `bfgs`), and is left unchanged otherwise (`skipped`).
The run has converged when, at an accepted point, the largest and RMS
projected gradient components and the largest and RMS components of the next
predicted step are all within their thresholds. The energy resolution is
$\varepsilon_E = 16 e \max(1, S)$ with
$S = \lvert E_1\rvert + \lvert E_2\rvert + E_{\mathrm{nuc}}$, the magnitudes
of the one-electron energy, the two-electron energy and the nuclear
repulsion (for UHF and ROHF the totals over the spins) at the accepted
point the step starts from (owner option (b), 2026-12-14). Rejection keeps
that scale. `thresholds.energy_resolution` reports only the final accepted
point's resolution, not the threshold used for each trial.

The earlier [calibration](../verification/gradients.md#part-c-implementation-record)
uses an empirical printed-energy proxy: Decimal differences of JSON energies,
including references, not reconstructed working-type values or optimizer
subtractions. Each line has 21 points $\mathsf r_j=\mathsf r_0+j\delta\mathsf d$,
$j=0,\ldots,20$, with parameter increment $\delta=2^{-10}$ bohr along a
non-unit integer direction $\mathsf d$ (Cartesian spacing $\delta\lVert\mathsf d\rVert$).
With $S$ fixed at the first reference point per line, the peak adjacent
energy-difference errors divided by $e\max(1,S)$ ranged from about 1.99 to
7.75. The smallest observed margins to 16 were about 2.1 (C2H4 binary32)
and 2.8 (NH2 binary64). This is not a general guarantee.

### Derivation

- Quadratic model and trust-region step [`OPT-EQ-003`](../formulation/gradients/geometry-optimization.md#opt-eq-003),
  ratio [`OPT-EQ-004`](../formulation/gradients/geometry-optimization.md#opt-eq-004),
  BFGS update [`OPT-EQ-005`](../formulation/gradients/geometry-optimization.md#opt-eq-005),
  convergence test [`OPT-EQ-006`](../formulation/gradients/geometry-optimization.md#opt-eq-006);
  derived in [`OPT-EQ-101`](../derivations/gradients/geometry-optimization.md#opt-eq-101)
  to [`OPT-EQ-105`](../derivations/gradients/geometry-optimization.md#opt-eq-105).
- The gradient of each evaluation: [`GRD-EQ-005`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-005)
  ([`mahoqc-scf-gradient`](mahoqc-scf-gradient.md#analytic-hartreefock-gradient)).
- Design: [`docs/design/gradients.md`](../design/gradients.md#optimizer)
  (parameters, acceptance table, [soft-mode limitation](../design/gradients.md#c19),
  [clarifications C1 to C19](../design/gradients.md#part-c-clarifications),
  [thresholds](../design/gradients.md#thresholds)).
- Symbolic verification: [`tools/symbolic/verify_optimization.py`](../../tools/symbolic/verify_optimization.py)
  (`OPT-TR-001` to `OPT-TR-005`).

### Basis

- R. Fletcher, A new approach to variable metric algorithms, *Comput. J.*
  13, 317–322 (1970), DOI [`10.1093/comjnl/13.3.317`](https://doi.org/10.1093/comjnl/13.3.317)
  ([bibliography](../references/bibliography.md#fletcher-1970)): the update
  of the Hessian approximation and its positivity condition.
- H. B. Schlegel, Optimization of equilibrium geometries and transition
  structures, *J. Comput. Chem.* 3, 214–218 (1982), DOI
  [`10.1002/jcc.540030212`](https://doi.org/10.1002/jcc.540030212)
  ([bibliography](../references/bibliography.md#schlegel-1982)): the four
  convergence measures (largest and RMS force and displacement).
- P. Pulay (1969), DOI [`10.1080/00268976900100941`](https://doi.org/10.1080/00268976900100941)
  ([bibliography](../references/bibliography.md#pulay-1969)): optimization of
  equilibrium geometries with analytic gradients, restricted to totally
  symmetric coordinates.
- The trust-region step, its multiplier and the ratio rules are derived in
  the MahoQC derivation; the numerical constants are design choices.
- Verification record: [`docs/verification/gradients.md`](../verification/gradients.md#part-c-implementation-record)
  (exact symbolic checks, synthetic surfaces with hand-derived rows, the
  unresolved-energy rule, H2 against an independent oracle bond length,
  independent gradients and energy differences at the final points, the
  calibration of the energy resolution, precision per type and the triangle's
  soft bond error).

<a id="optimization-with-mp2"></a>
## Optimization with MP2

### Details

`"method": {"name": "rhf", "correlation": "mp2"}` (`uhf` and `rohf` likewise) optimizes the second-order energy of [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md#second-order-gradient), for ROHF with its [singles](mahoqc-mp2.md#rohf-second-order-energy). At every evaluation the program runs the SCF, the energy, its densities, one response equation and the gradient. Everything else on this page holds unchanged. For the water input [above](#input) with MP2 and one frozen orbital:

```json
{
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"geometry": {"file": "water.xyz"}, "charge": 0, "multiplicity": 1},
  "basis": {"name": "sto-3g"},
  "method": {"name": "rhf", "correlation": "mp2"},
  "mp2": {"frozen_core": 1},
  "optimization": {"max_iterations": 50},
  "numerics": {"scalar_type": "binary64"}
}
```

```text
row  energy (hartree)     max_force  ratio    accepted  mixing
1    -74.99894517362490   9.2e-02             true
2    -74.99827991774026   7.6e-02    -0.044   false     4.9e-03
3    -75.00437526875069   4.3e-02     0.932   true      1.3e-03
...
9    -75.00604031901624   1.9e-07     1.024   true      1.9e-07
final_energy   total -74.96448204350526, mp2_total and mp2_corrected -75.00604031901624
thresholds     max_force 2.4e-07, gradient_noise 1.0e-10
warnings       stability of the RHF solution was not tested
               Symmetric optimization: ...
               Constrained SCF excludes spatially broken branches; stability was not tested
```

The O–H distance is 1.9152 bohr and the angle 97.28°, against 1.8697 bohr and 100.0° without MP2. The [frequencies](mahoqc-frequencies.md#frequencies-with-mp2) at this geometry follow with the same `method` and `mp2`.

<a id="two-energies"></a>
**Two energies.** `iterations[].energy` and `final_energy.mp2_corrected` are the energies that the optimizer compares. `final_energy.mp2_total` is the MP2 energy as `mahoqc-mp2` prints it, and the one to report. They differ by `energy_correction`, which removes the error of first order that an SCF leaves behind when it stops at a small residual ([explanation](mahoqc-mp2-gradient.md#two-energies)). `final_energy.total` stays the energy of the **determinant**. Above the largest correction was $3\cdot10^{-13}$ hartree.

<a id="exchange-of-frozen-orbitals"></a>
**Exchange of frozen orbitals.** The frozen orbitals are the lowest ones at each geometry. If a frozen and an active orbital change places between two points, the energy can jump, since another set of electrons is correlated. The program carries the frozen and the active orbitals of the start of each step to the new geometry and compares these two spaces with the new ones: `frozen_active_mixing` is the largest overlap that a normalized **combination** of the new frozen orbitals has with one of the old active orbitals, or the reverse, so that it can exceed the overlap of every single pair. Above $1/\sqrt2$ the run **stops with an error**, also at a trial that would have been refused, because the program can no longer rely on following one smooth energy surface. A value above the limit does not prove a jump, and a small one does not exclude it.
What helps: another `mp2.frozen_core`, so that the cut lies in a wide gap (`final_mp2` and `mahoqc-mp2` print it as `freeze_gap`), a start nearer to the minimum, or a smaller `max_trust_radius`.

- A **slow drift** over many steps is not found, since each step is compared with its own start only. Nor is every change of the electronic state: `branch_overlap` below $1/\sqrt2$ gives a warning as without MP2, and smaller changes give nothing.
- No orbital frozen, or all of a spin: there is no such measure and no such error.

<a id="observations-along-a-path"></a>
**Observations.** The solver of the response reports a direction of negative curvature or a nearly singular equation [if it meets one](mahoqc-mp2-gradient.md#stability-and-the-response). The run goes on. The warning can come from a refused trial, far from the result. Only the flags in `final_mp2_gradient.response` speak of the final determinant, and the rows say where else something was seen. **Neither the flags nor their absence is a test of stability**: `stability` is `not_tested` in every output.

<a id="noise-with-mp2"></a>
**Noise and thresholds.** The scale of the noise of a gradient component is $\varepsilon_g=2\tau_{\mathrm S}+5\tau_{\mathrm R}$ in hartree per bohr, printed as `thresholds.gradient_noise`, $1.0\cdot10^{-10}$ in binary64 by default. $\tau_{\mathrm S}$ and $\tau_{\mathrm R}$ are `mp2_orbital_gradient` and `mp2_response` of the output `thresholds`: each is the **smaller** one of the request (`orbital_gradient`, `mp2_response`) and the default. $\varepsilon_g$ is the floor of `max_force` and `rms_force` with MP2: a value below it is refused. The defaults of both lie above it in every type.
Smaller requests lower $\varepsilon_g$; larger ones change nothing in it. The SCF itself does stop at a larger `orbital_gradient` or `energy_change`, but the MP2 reference and the response are tested against the smaller values, so that a loose SCF can end in the [error of the reference](mahoqc-mp2-gradient.md#input) `MP2 achieved orbital gradient=<v> must be below <limit>` (or `energy change`).
Near a singular response equation the errors of energy and gradient can exceed these scales. The run can then refuse good steps and end with a collapsed trust radius.

**Not available:** density matrices (see `mp2_gradient.density` above), local or scaled variants, internal coordinates. In [nearly dependent bases](mahoqc-mp2-gradient.md#near-dependence) a point can be refused, and digits are lost.

### Derivation

- Energy and gradient that belong together, and the errors that the optimizer sees: [`PTH-EQ-004`](../formulation/gradients/correlated-paths.md#pth-eq-004), [`PTH-EQ-005`](../formulation/gradients/correlated-paths.md#pth-eq-005), [`PTH-EQ-006`](../formulation/gradients/correlated-paths.md#pth-eq-006); derived [here](../derivations/gradients/correlated-paths.md#pth-eq-104).
- Sets carried to the next geometry [`PTH-EQ-001`](../formulation/gradients/correlated-paths.md#pth-eq-001) and their mixing [`PTH-EQ-002`](../formulation/gradients/correlated-paths.md#pth-eq-002), with its meaning in [`PTH-EQ-003`](../formulation/gradients/correlated-paths.md#pth-eq-003).
- The correction [`RSP-EQ-011`](../formulation/gradients/orbital-response.md#rsp-eq-011), for ROHF [`RSP-EQ-019`](../formulation/gradients/rohf-response.md#rsp-eq-019), and the gradient [`RSP-EQ-020`](../formulation/gradients/correlated-gradients.md#rsp-eq-020).
- [Design](../design/mp2-gradients.md#paths): evaluator, events, noise, input, output, errors.

### Basis

The gradient rests on the sources named for [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md#gradient-verification), among them [Handy et al. (1985)](../references/bibliography.md#handy-1985), DOI 10.1016/0009-2614(85)87031-7, and for ROHF [Lauderdale et al. (1992)](../references/bibliography.md#lauderdale-1992), DOI 10.1063/1.463664; the optimizer on those [above](#trust-region-bfgs-optimization). The measure of the exchange and the scale of the noise are choices of this project.
Verification: [evaluator](../verification/mp2-gradients.md#part-e-results) and [programs](../verification/mp2-gradients.md#part-e-step-2). [Final geometries](../verification/mp2-gradients.md#part-e-step-3) against energies and gradients of 512 bits and against another program.

<a id="optimization-with-cc"></a>
## Optimization with CCSD and CCSD(T)

### Details

`"method": {"name": "rhf", "correlation": "ccsd(t)"}` (`"ccsd"`, `uhf` and `rohf` likewise) optimizes the energy of [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md#cc-gradient). Every evaluation is one run of that program with order one: SCF, amplitudes, for `ccsd(t)` the triples, multipliers, densities, one response equation, gradient. The amplitudes start **from zero at every geometry**, so that no point depends on the solution of another one. What the [section on MP2](#optimization-with-mp2) says about the two energies, the [exchange of frozen orbitals](#exchange-of-frozen-orbitals) and the [observations](#observations-along-a-path) holds here with `cc` in the names. For the water input [above](#input) with one frozen orbital:

```json
{
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"geometry": {"file": "water.xyz"}, "charge": 0, "multiplicity": 1},
  "basis": {"name": "sto-3g"},
  "method": {"name": "rhf", "correlation": "ccsd(t)"},
  "cc": {"frozen_core": 1},
  "optimization": {"max_iterations": 50},
  "numerics": {"scalar_type": "binary64"}
}
```

```text
row  energy (hartree)     max_force  ratio    accepted  norms: amplitude_singles, amplitude_doubles
1    -75.01302701161669   1.1e-01             true      0.0195  0.1636
2    -75.01452209783360   7.6e-02     0.070   true      0.0266  0.2252
3    -75.02066134571058   4.1e-02     1.122   true      0.0250  0.2082
...
9    -75.02314360100966   1.5e-08     1.000   true      0.0225  0.1913
final_energy   total -74.96256909991993, cc_total and cc_corrected -75.02314360100966
thresholds     max_force 2.4e-07, gradient_noise 1.3e-10
```

The O–H distance is 1.9433 bohr and the angle 96.77°. The [frequencies](mahoqc-frequencies.md#frequencies-with-cc) follow with the same `method` and `cc`. These numbers are illustrations and no reference values.

<a id="cc-another-solution"></a>
**A wrong state can be optimized without any error.** No check tells one coupled-cluster solution from another ([why](mahoqc-cc-gradient.md#another-solution)), and amplitudes that start from zero do not make a point independent of the **determinant**. The example uses the default, the core guess at the first point. **From a stretched geometry the SCF can end on an excited determinant, and each later step starts from its orbitals.** The optimizer then follows a smooth surface of the wrong state to its end. N2 in 6-31G, CCSD, two frozen orbitals, symmetry off, `cc.max_iterations` 2000:

| Start, bohr | Result: distance, bohr | `cc_corrected`, hartree | Evaluations of the amplitudes in each row | `amplitude_doubles` |
| ---: | ---: | ---: | ---: | ---: |
| 2.0821 | 2.1318 | -109.096013 | 20 to 22 | 0.31 to 0.37 |
| 2.6 | **4.1345** | **-108.603314** | 149 to 390 | 0.53 to 1.69 |

Both runs meet every threshold and exit with status 0, which says that they converged and not that the state is the ground state; the second result is 0.49 hartree too high. It took 13 evaluations, the start and one refused trial included. What the output shows:

- `iterations[].cc.scf_total` and `final_energy.total`, the energy of the **determinant**: compare that of row 1 with a `mahoqc-scf` run **at the same geometry**, symmetry on, with the [occupations](symmetry.md#fixed-occupations) of the equilibrium fixed. Orbitals of another geometry cannot be [used](#guess-and-restart). Afterwards it must not jump.
- `branch_overlap` sees a change **between** two points. The smallest one here was about 0.998, since the state was wrong from the start.
- Slow convergence of the amplitudes, large `norms`, in `final_cc.amplitudes` single doubles near one (here -0.72) or a [large T1 diagnostic](mahoqc-cc.md#t1), and, as here, the warning on negative curvature beside the two that every run prints. With the default of 100 evaluations this run would have ended with `not_converged`: ask why before you raise the number.
- A **jump** of `norms` between accepted rows at a steady `scf_total` is a sign that the amplitudes went to another solution. The optimizer itself sees such a jump only if the energy does not fit to the gradient; then steps are refused, or the run ends with a collapsed trust radius.

Start near the equilibrium geometry and fix the occupations if the state is in doubt. Check the determinant before you interpret [frequencies](mahoqc-frequencies.md): real frequencies show a minimum of the surface that was followed, not the right state.

<a id="noise-with-cc"></a>
**Noise and thresholds.** $\varepsilon_g=2\tau_{\mathrm S}+5\tau_{\mathrm R}+\tau_r+\tau_\lambda$ in hartree per bohr: twice the threshold of the orbital gradient, five times `cc_response`, and `cc_residual` and `cc_multipliers`, each as it is in effect, thus never above its default. It is printed as `gradient_noise`, $1.3\cdot10^{-10}$ in binary64 by default, and is the floor of `max_force` and `rms_force`: a smaller request is refused, a smaller default raised.
The defaults of the last two thresholds grow with the number of retained orbitals, in `binary32` from 14 on, and this number is known after the first SCF only. So the floor is tested **twice**: before the SCF with the least value it can have, and once more directly after it. A request between the two is refused after the SCF.
The factors come from [measurements](../verification/cc-gradients.md#part-d-noise) on small molecules near equilibrium. Stretched bonds can have larger errors; then good steps can be refused.

**Cost.** One evaluation costs as much as one run of `mahoqc-cc-gradient`; an optimization takes about ten to twenty of them. **Not available:** density matrices, amplitudes of the step before as a start, internal coordinates.

### Derivation

- The energy that goes with the gradient, [`CCG-EQ-067`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-067), and the gradient [`CCG-EQ-064`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-064).
- What the optimizer needs of them: [`PTH-EQ-004`](../formulation/gradients/correlated-paths.md#pth-eq-004) to [`PTH-EQ-006`](../formulation/gradients/correlated-paths.md#pth-eq-006). Frozen sets: [`PTH-EQ-001`](../formulation/gradients/correlated-paths.md#pth-eq-001), [`PTH-EQ-002`](../formulation/gradients/correlated-paths.md#pth-eq-002).
- [Design](../design/cc-gradients.md#paths).

### Basis

The gradient rests on the sources of [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md#cc-gradient), among them [Salter et al. (1989)](../references/bibliography.md#salter-1989), DOI 10.1063/1.456069, and for CCSD(T) [Watts et al. (1993)](../references/bibliography.md#watts-1993), DOI 10.1063/1.464480; the optimizer on those [above](#trust-region-bfgs-optimization). The scale of the noise is a choice of this project.
Verification: [part F](../verification/cc-gradients.md#part-f-results).

<a id="search-subspace-rigid-motions-and-symmetry"></a>
## Search subspace: rigid motions and symmetry

### Details

A rigid translation leaves the gradient unchanged; a rigid rotation rotates
it. The energy directional derivative along an invariant rigid motion is
zero (see [gradient assumptions](mahoqc-scf-gradient.md#symmetry-behaviour)).
At each accepted geometry the optimizer removes unweighted rigid directions
about the centroid. Two passes of modified Gram–Schmidt retain a direction
only for squared residual strictly above $64e\max(1,\gamma)$, where $\gamma$
is the largest squared norm of the raw vectors. This typically gives six
directions, five for a linear arrangement or three for one atom; near-linear
or poorly scaled structures can change the numerical count. With symmetry enabled the
search is restricted further to the displacements fixed by every operation of
the kept group (the average of the operations for a finite group, the common
fixed space of the generators for a linear molecule or an atom), and every
new geometry is projected back onto the group at its fixed action. A single
atom has no search direction: it converges at the first evaluation.

### Derivation

- External displacement vectors [`OPT-EQ-001`](../formulation/gradients/geometry-optimization.md#opt-eq-001),
  projector onto the search subspace [`OPT-EQ-002`](../formulation/gradients/geometry-optimization.md#opt-eq-002);
  the commutation of the update with the group action [`OPT-EQ-106`](../derivations/gradients/geometry-optimization.md#opt-eq-106).
- Gradient invariance and covariance: [`GRD-EQ-006`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-006),
  [`GRD-EQ-007`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-007);
  geometry projection at fixed action [`SYM-EQ-002`](../formulation/symmetry/point-groups.md#sym-eq-002).
- Design: [`docs/design/gradients.md`](../design/gradients.md#rigid-motion-vectors)
  (rigid-motion vectors in `system`, judge decision J2),
  [symmetry constraint](../design/gradients.md#symmetry-constraint),
  [symmetry interaction](../design/gradients.md#symmetry-interaction-proposed).

### Basis

- P. Pulay (1969), Sec. 5 ([bibliography](../references/bibliography.md#pulay-1969)):
  the relaxation restricted to totally symmetric coordinates.
- T. Helgaker, P. Jørgensen and J. Olsen (2000), the invariance discussion
  following Eq. (4.2.73) ([bibliography](../references/bibliography.md#helgaker-jorgensen-olsen-mest)).
- The point-group sources of the [Symmetry](symmetry.md#basis) page.
- Verification record: [`docs/verification/gradients.md`](../verification/gradients.md#part-c-implementation-record)
  (the rank 6, 5, 3 and the cutoff at nearly linear geometries, rigid-motion
  invariance of the optimization, symmetric runs keeping the group).
