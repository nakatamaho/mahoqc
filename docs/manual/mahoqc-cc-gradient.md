# `mahoqc-cc-gradient`

Verified at M11 part E

Run an RHF, UHF or ROHF calculation, add the CCSD or CCSD(T) energy of [`mahoqc-cc`](mahoqc-cc.md), and give the analytic nuclear gradient of the sum and its one- and two-particle density matrices, all at one geometry.

**Status.** The program was written in M11 part E by an AI agent (2026-12-30); it was reviewed and judged by AI agents and accepted by the owner on 2026-12-31. The gradients of the library behind it were tested against differences of energies with 512 bits, the density matrices against exact reference values and as derivatives of the energy ([record](../verification/cc-gradients.md#part-e-results)). There is no comparison with another program yet.

- `results.gradient` is the derivative of the energy of the model, $E_{\mathrm{CCSD}}$ or $E_{\mathrm{CCSD(T)}}$, with the orbitals and, if asked for, the frozen core following the nuclei.
- `results.cc` is the record of `mahoqc-cc`. `results.cc_gradient.corrected_energy` is the energy that [goes with the gradient](#two-energies). They differ in the last digits.
- `results.energy`, `results.densities` and `results.spin_squared` stay those of the reference determinant.
- **No run can tell whether it found the coupled-cluster solution that you want.** Read [this section](#another-solution) before you trust a gradient far from an equilibrium geometry.

## Usage

Run `mahoqc-cc-gradient input.json > result.json`, or supply JSON on standard input. In a writable directory with the installed programs on `PATH`:

```bash
mahoqc-cc-gradient - > result.json <<'JSON'
{
  "schema": {"name":"mahoqc-input", "version":2},
  "system": {"charge":0, "multiplicity":1, "geometry":{"unit":"bohr", "atoms":[
    {"element":"H", "position":[0,0,0]}, {"element":"H", "position":[0,0,1.4]}]}},
  "method":{"name":"rhf"}, "basis":{"name":"sto-3g"}, "cc":{"model":"ccsd"},
  "cc_gradient":{"density":{"max_order":2, "write":["relaxed_mo", "two_particle_relaxed"]}},
  "numerics":{"scalar_type":"binary64"}, "output":{"prefix":"h2"}
}
JSON
```

The energy is -1.11671432517577 hartree for the reference and -1.13727594378272 with CCSD, which is exact for two electrons in this basis; `gradient` is $+0.0052922148177$ hartree/bohr on the second atom along $z$, and the force has the opposite sign.
Both matrices are in files, `h2.cc_rdm1_relaxed.bin` and `h2.cc_rdm2_relaxed.bin`. Leave `cc_gradient` out for the gradient alone. Two [samples](../../samples/M000011/README.md) are ready to copy: the [gradient of water](../../samples/M000011/cc-grad-water/README.md) with CCSD(T), a frozen core and a density file, and the [density matrices of NH2](../../samples/M000011/cc-grad-nh2-density/README.md) for ROHF.

<a id="input"></a>
## Input

The [SCF input](mahoqc-scf.md#input) for one function kind, `cc` as for [`mahoqc-cc`](mahoqc-cc.md#input), and `cc_gradient`; [`mahoqc-optimize`](mahoqc-optimize.md#optimization-with-cc) and [`mahoqc-frequencies`](mahoqc-frequencies.md#frequencies-with-cc) accept its member `max_iterations` but not `density`. Here `cc.model` names the model, and `method.correlation`, the key of those two, is refused.

| Key | Type and default | Values |
| --- | --- | --- |
| `cc` | object, optional | The six keys below; omit or use `{}` for all defaults |
| `cc.model` | string, `ccsd` | `ccsd` or `ccsd(t)` |
| `cc.formulation` | string, `auto` | `closed_shell` (RHF only), `spin_orbital`, or `auto`: closed shell for RHF, spin orbitals otherwise. Both give the same gradient for RHF within the thresholds; `spin_orbital` needs about three times the memory |
| `cc.frozen_core` | integer, 0 | Zero through the smaller spin population: this many lowest occupied orbitals **of each spin** are [frozen](mahoqc-cc.md#frozen-core) |
| `cc.max_iterations` | integer, 300 for `mpfr`, 100 for the other types | At least 2. Evaluations of the amplitudes, and as many again of the multipliers |
| `cc.diis_size` | integer, 8 | 0 through 8, for both iterations |
| `cc.memory_mib` | integer, 512 | 1 through 8796093022207 MiB, for [each phase](#memory) apart |
| `cc_gradient` | object, optional | Omit or use `{}` for all defaults |
| `cc_gradient.max_iterations` | integer, 200 | At least 1. Steps of the solver of the response equation |
| `cc_gradient.density` | object, optional | `cc_gradient.density.max_order` and `cc_gradient.density.write` |
| `cc_gradient.density.max_order` | integer, 1 | 1 or 2. With 2 both matrices of order two are made and checked, also if none is written |
| `cc_gradient.density.write` | array of strings, empty | Distinct names of [files](#files): `unrelaxed_mo`, `relaxed_mo`, `relaxed_ao`, `energy_weighted_ao`, and with `max_order` 2 `two_particle_unrelaxed`, `two_particle_relaxed` |
| `numerics.thresholds.cc_residual` | positive finite real, $\max(8e^{3/4},32\,e\,n)$ hartree | Norm of the residual of the amplitudes. $e$ is the spacing of the type at one, $n$ the number of retained orbitals |
| `numerics.thresholds.cc_energy_change` | positive finite real, $16e^{4/5}$ hartree | Last change of the CCSD energy |
| `numerics.thresholds.cc_multipliers` | positive finite real, $\max(8e^{3/4},32\,e\,n)$ hartree | Norm of the residual of the [multipliers](#multipliers). Other names, among them `numerics.thresholds.cc` and `numerics.thresholds.cc_gradient`, are refused |
| `numerics.thresholds.cc_response` | positive finite real, $8e^{3/4}$ hartree | Largest residual of the response equation |
| `schema.name`, `schema.version` | string, integer, required | `mahoqc-input`, `2` |
| `system.geometry` (`unit`, `atoms` with `element` and `position`, or `file`) | object, required | [Inline atoms or XYZ file](input-document.md#geometry); angstrom unless inline bohr specified |
| `system.charge`, `system.multiplicity` | integers, required | [Valid spin populations](mahoqc-system.md); RHF requires multiplicity 1 |
| `method.name` | string, required | `rhf`, `uhf` or `rohf` |
| `method.max_iterations` | integer, 200 | At least 2 evaluations of the SCF |
| `method.guess` | object, core | `method.guess.kind` (required string) is `core` without selectors or `restart` with exactly one selector |
| `method.guess.file`, `method.guess.record` | string path or object, no default | Successful version-3 output of `mahoqc-scf` or `mahoqc-scf-gradient` at the same geometry, or its archived starting data; [below](#replay) |
| `basis.name` | string, required unless using shells | [Named basis](mahoqc-integrals.md#the-basis-section) |
| `basis.shells` | array, instead of name | Inline shells with `atom`, `angular_momentum`, `exponents`, `coefficients` |
| `basis.functions` | string, `spherical` | `spherical` or `cartesian`, not `both` |
| `symmetry.enabled` | Boolean, true | False keeps the original geometry; do not combine with other symmetry keys |
| `symmetry.point_group`, `symmetry.subgroup` | string, string or object, absent | [Request projection](symmetry.md#requested-point-group) or [select a subgroup](symmetry.md#subgroup-selection) by name or `symmetry.subgroup.generators` |
| `symmetry.occupations` | array, automatic filling | [Whole-copy counts](symmetry.md#fixed-occupations) with `species`, `alpha`, `beta` |
| `numerics.scalar_type` | string, required | `binary32`, `binary64`, `binary128`, `mpfr` as built |
| `numerics.precision_bits`, `numerics.threads` | integers, 256 and 1 | MPFR only, 256–65536 bits; [backend threads](input-document.md#numerics) as supported |
| `numerics.thresholds.overlap_eigenvalue`, `numerics.thresholds.energy_change`, `numerics.thresholds.orbital_gradient`, `numerics.thresholds.symmetry_distance` | positive finite reals, [SCF defaults by precision](mahoqc-scf.md#input) | Dimensionless, hartree, hartree and bohr |
| `output.directory`, `output.prefix`, `output.inline_limit` | string, string, nonnegative integer | [Common defaults](input-document.md#output). On standard input a prefix is needed, since the SCF always writes files |

In binary64 the first term, $1.46\cdot10^{-11}$ hartree, decides for `cc_residual` and `cc_multipliers`; it is also the default of `cc_response`. The [table of `mahoqc-cc`](mahoqc-cc.md#input) has the other types.

<a id="thresholds"></a>
**A larger threshold does not loosen a run.** The value in effect of each of the four `cc_` thresholds is the smaller one of the request and the default; it is printed in `thresholds`, while `input` keeps the request. The reason is that the residuals of the amplitudes, the multipliers and the response enter the gradient in first order; `cc_energy_change` is no residual but a second condition for the end of the iteration of the amplitudes, and is kept as strict. `mahoqc-cc`, which gives an energy alone, does use a larger `cc_residual`. Smaller values tighten the calculation. Loose SCF thresholds are treated as in [`mahoqc-cc`](mahoqc-cc.md#input).

<a id="replay"></a>
### Replay

The echo `input` is complete, defaults included; those of `cc_residual` and `cc_multipliers` depend on the number of retained orbitals and are filled in after the SCF. To repeat a run save the echo as JSON in the original input directory and run that file, with the `guess_coefficients_` copies in `output.directory`; results and files are then the same bits in the same numerical context. The rules are those of the [SCF archive](mahoqc-scf.md#restart-archive). **An output of this program is no restart file**, for itself or for another program. Amplitudes and multipliers are not written, and every run starts them anew.

| Archive object | Context | Members as in the [SCF table](mahoqc-scf.md#restart-archive) |
| --- | --- | --- |
| `method.guess.record` | `method.guess` | `method`, `symmetry`, `atoms`, `n_alpha`, `n_beta`, `scalar_type`, `basis`, `inline_shells`, `orbitals` |
| `method.guess.record.atoms[i]` | `atoms` | `atomic_number`, `position` |
| `method.guess.record.atoms[i].position` | `position` | Inline `unit`, `shape`, `values` in bohr, optional `complex`; no side-car `file`, `element_type`, `precision_bits`, `byte_order`, `symmetry` or `sha256` |
| `method.guess.record.orbitals.<spin>` | `orbitals.<spin>` | `occupations`, `coefficients` for spatial or alpha and beta blocks |
| `method.guess.record.orbitals.<spin>.coefficients` | `coefficients` | `unit`, `shape`, `file`, `element_type`, `precision_bits`, `complex`, `byte_order`, `symmetry`, `sha256` as applicable; inline `values` refused |
| `method.guess.record.symmetry` | `results.symmetry` | `enabled` only when off; otherwise [SCF symmetry results](mahoqc-scf.md#symmetry-results) and archive context: `detected_group`, `requested_group`, `higher_symmetry_unresolved`, `geometry_used`, `center`, `axes`, `symmetrized_geometry`, `displacements`, `max_displacement`, `working_group`, `working_axes`, `selection`, `species`, `blocks`, `occupations`, `descent`, `constrained`, `detected`, `working` as applicable |

<a id="output"></a>
## Output

Version 3, `provenance.program` = `mahoqc-cc-gradient`. `results` has the [SCF results](mahoqc-scf.md#output) and then, in this order:

| Member | Content |
| --- | --- |
| `cc` | The [member of `mahoqc-cc`](mahoqc-cc.md#output). For the same input with the same thresholds in effect all numbers are the same bits, with two exceptions for `ccsd(t)`: the energies in `triples` are summed in another order and agree within rounding only, and `memory.planned_bytes.triples` is that of the triples here |
| `geometry` | The geometry of the calculation in bohr, projected with symmetry on |
| `gradient` | $[3,N_{\mathrm{nuc}}]$, `hartree_per_bohr`: derivative of the energy, not the force |
| `gradient_terms.hartree_fock` | `nuclear_repulsion`, `one_electron`, `two_electron`, `overlap`, `truncation` and their sum `total`, bit for bit those of [`mahoqc-scf-gradient`](mahoqc-scf-gradient.md#output) |
| `gradient_terms.correlation` | `one_electron`, `two_electron_separable`, `two_electron_nonseparable`, `overlap`, `truncation`. The ten terms add up to `gradient` |
| `gradient_diagnostics` | [Members of `mahoqc-scf-gradient`](mahoqc-scf-gradient.md#output), here of the total |
| `cc_gradient` | The table below |

| Member of `cc_gradient` | Content |
| --- | --- |
| `energy_correction` | `amplitudes`, `orbitals` and `total`, hartree: what removes the error of the energy that is of **first** order in the residuals of the amplitudes and of the SCF ([two energies](#two-energies)) |
| `corrected_energy` | $E_{\mathrm{rc}}$, hartree: the total energy of the model plus `energy_correction.total` |
| `amplitude_residual` | Norm of the residual of the amplitudes, formed once more after the iterations, hartree |
| `multipliers` | `iterations`; `residual` of the last one, hartree, null without an excitation; `history` with `iteration`, `residual`, `diis_pairs`; `singles_norm`, `doubles_norm`, over unique spin-orbital elements; `forbidden_singles`, `forbidden_doubles`, the parts that the point group forbids, null with symmetry off |
| `triples` | Null for `ccsd`. `second_pass_difference`: the energy of the triples is summed over holes and once more over particles, and this is the difference; its `limit`; `smallest_denominator`, magnitude. Hartree; the last is null without a triple excitation |
| `condition_residual` | Largest occupied–virtual element of the Fock matrices, for ROHF of the conditions of the determinant, hartree. Zero at an exact solution |
| `response` | `unknowns`, `iterations`, `residual_checks` (counts); `residual`, hartree; `max_multiplier`, dimensionless; `negative_curvature_observed`, `near_singular_observed`; `stability`, always `not_tested`. The meaning is that of [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md#stability-and-the-response) |
| `density.max_order` | As requested |
| `density.frame` | `alpha`, `beta`: the coefficient file to which the matrices of a spin refer, `coefficients_spatial` for both with RHF and ROHF; `orbitals`, their number |
| `density.natural_occupations` | `unrelaxed` and `relaxed`, each with `spin_summed` and, for UHF and ROHF, `alpha` and `beta`: decreasing lists, dimensionless |
| `density.species_defect` | Largest elements between inequivalent species of the unrelaxed and the relaxed correction (`unrelaxed`, `relaxed`, dimensionless) and of the energy-weighted matrix (`energy_weighted`, hartree). Null with symmetry off. No limit belongs to them |
| `density.order_two` | Null with `max_order` 1; otherwise for `unrelaxed` and `relaxed` the `energy` formed from the matrices and its `target`, hartree, and the `whole_trace` $\sum_{PR}\Gamma^{PR}_{PR}$, dimensionless |
| `density.checks` | [One record for each comparison](#checks): `check`, `matrix`, `spin`, `removed_spin`, `part` (always null here), `value`, `limit` |
| `density.side_cars` | The descriptions of the [files](#files) by their names in `write`; `relaxed_ao` is an object with `total` and, for UHF and ROHF, `alpha` and `beta` |
| `memory` | `phases` with the planned bytes of `amplitudes`, `triples`, `multipliers`, `residual_check`, `densities`, `response`, `contraction`, `order_two`; `peak_bytes`, the largest; `limit_bytes` |

`thresholds` adds to those of `mahoqc-cc`: `gradient_symmetry`, the [gate of the covariance](mahoqc-mp2-gradient.md#covariance-gate) of `gradient`, hartree/bohr; `cc_multipliers`, hartree; `cc_multipliers_forbidden`, dimensionless, null with symmetry off; `cc_response`, hartree; `cc_response_resolution`, dimensionless; `cc_density`, the limits of `checks` in the same order.

<a id="files"></a>
### Files

Only on request, and always as files, whatever `output.inline_limit` says. All contain the part of the determinant.

| Name in `write` | Quantity in the file name | Content |
| --- | --- | --- |
| `unrelaxed_mo`, `relaxed_mo` | `cc_rdm1_unrelaxed`, `cc_rdm1_relaxed` | $\gamma$ over the orbitals of `frame`, [packed](../design/side-car-format.md#rdm-spin-blocks), order 1: beta block, then alpha |
| `relaxed_ao` | `density_cc_relaxed_total`; for UHF and ROHF also `density_cc_relaxed_alpha`, `density_cc_relaxed_beta` | Relaxed $\gamma$ over basis functions, $[K,K]$ |
| `energy_weighted_ao` | `density_cc_energy_weighted` | Whole energy-weighted matrix, $[K,K]$, hartree |
| `two_particle_unrelaxed`, `two_particle_relaxed` | `cc_rdm2_unrelaxed`, `cc_rdm2_relaxed` | $\Gamma$, packed, order 2; 73 MiB in binary64 for 60 orbitals |

Layout, orbitals and units are those of `mahoqc-mp2-gradient`, whose page has a [short program that reads them](mahoqc-mp2-gradient.md#reading-the-files); put `cc_gradient` in the place of `mp2_gradient` there. For the run above it prints 0.987295204753726 for $\gamma^{0\alpha}_{0\alpha}$ and -0.111997247394855 for $\Gamma^{0\alpha,0\beta}_{1\alpha,1\beta}$.

No final name is touched before every check of the run has passed and every density file is complete; a failure before that leaves files of an earlier run as they were. From then on each file is renamed by itself; the set is **not** replaced as one. Then the density files get their names in the order of the table, and after them the driver writes the copies of the guess and the files of the SCF ([order for all programs](outputs.md#publication-order)). A failure in this last stage leaves the files that already have their names. Use files of a successful output alone; it has their checksums.

<a id="warnings-errors-and-exit-status"></a>
## Warnings, errors and exit status

| Warning | When |
| --- | --- |
| Those of the [SCF](mahoqc-scf.md#warnings-errors-and-exit-status) | As there |
| `spin_squared is that of the reference determinant; the coupled-cluster wave function is in general not a spin eigenfunction` | UHF and ROHF, always |
| Those of the [gradient](mahoqc-scf-gradient.md#warnings-errors-and-exit-status) for the total | As there, with [these gates](mahoqc-mp2-gradient.md#force-and-torque-gates) |
| `stability of the RHF solution was not tested`, `UHF`, `ROHF` likewise | Always |
| `Negative curvature was observed in the response equation: the Hartree-Fock solution appears not to be a minimum.` | Observed by the solver |
| `The response appears nearly singular. Relaxed density matrices and natural occupations may be nonunique or inaccurate. A small residual does not establish the accuracy of the forces.` | Observed by the solver |
| `The coupled-cluster solution was reached from zero amplitudes; no check identifies it among several solutions.` | **Always**, [below](#another-solution) |

Exit 0 on success, 1 on [error](outputs.md#error-documents), without results and, before the first final name, without a new file. Errors come in this order; those of the SCF and of `mahoqc-cc` keep their texts.

| Condition | Kind | Location |
| --- | --- | --- |
| Input as for `mahoqc-scf`; `cc` or `cc_gradient` is no object | `invalid_input` | At the key |
| `cc` with its two thresholds, formulation and core, as [`mahoqc-cc`](mahoqc-cc.md#warnings-errors-and-exit-status) | `invalid_input` | At the key |
| `cc_gradient`: unknown key, value out of range, unknown or repeated name in `write`, a file of order two with `max_order` 1 | `invalid_input` | At the key or element, for example `cc_gradient.density.write[1]` |
| `cc_multipliers`, then `cc_response` not positive | `invalid_input` | `numerics.thresholds.cc_multipliers`, `numerics.thresholds.cc_response` |
| A [complex scalar type](input-document.md#complex-types) | `unsupported` | `numerics.scalar_type` |
| Guess, SCF | As `mahoqc-scf` | |
| Reference, gaps and core; an energy denominator too close to zero | As `mahoqc-cc` | |
| A size is not representable | `unsupported` | null |
| `CC <phase> phase needs <n> bytes and the limit is <m>`, the phase that needs most | `invalid_input` | `cc.memory_mib` |
| `CCSD did not converge after <m> evaluations: ...` | `not_converged` | null |
| Amplitudes that the point group forbids are too large | `numerical_failure` | null |
| `ccsd(t)`: the energies of the triples summed over holes and over particles disagree | `numerical_failure` | null |
| `CC multipliers did not converge after <m> evaluations: ...` | `not_converged` | null |
| Multipliers that the point group forbids are too large | `numerical_failure` | null |
| Checks of the unrelaxed matrix, `trace`, `energy_one`: `CC density check <name>, <matrix>, ...: value=<v> must be at most <l>` ([meaning](#checks)) | `numerical_failure` | null |
| `Orbital response: ... did not converge ...` after `cc_gradient.max_iterations` steps | `not_converged` | null |
| The response solver did not reach the threshold, or invalid arithmetic in it | `numerical_failure` | null |
| Checks of the relaxed matrix, then `occupations` of both | `numerical_failure` | null |
| A term of the gradient not finite, a gap in the overlap spectrum, the covariance defect above its gate | `numerical_failure` | null, as `mahoqc-scf-gradient` |
| With `max_order` 2: `partial_trace` and `energy_two` of the unrelaxed matrix, its file, then the same for the relaxed one | `numerical_failure`; for a file as below | null |
| A file without a name: standard input without a prefix | `invalid_input` | `output.prefix` |
| A file cannot be written or renamed | `io_failure` | `output.directory` |

The text of an error can begin with `Detected group: <name>;`. A number that is not finite is a `numerical_failure` where it arises.

<a id="not-converged"></a>
### If the amplitudes or the multipliers do not converge

- **Nearly dependent basis functions.** In binary64 the residual can come to rest above the default threshold, whatever the number of iterations. Six hydrogen atoms in a chain, 1 bohr apart, in cc-pVDZ (smallest overlap eigenvalue $8\cdot10^{-6}$) stay near $4\cdot10^{-10}$ hartree after 1000 evaluations, 25 times the default, and the run ends with `not_converged`. A larger `cc_residual` [does not help here](#thresholds). What does:
  - a larger `numerics.thresholds.overlap_eigenvalue`, which drops the dependent combinations. With `1e-5` this run drops one and converges in 19 evaluations; the CCSD energy rises by $7\cdot10^{-4}$ hartree, because the basis is smaller, so use the same number of functions for energies that you compare;
  - a wider scalar type: in binary128 it converges in 43 evaluations with the whole basis, in 106 s in place of 2 s.
- **MPFR.** 300 evaluations, the default, can be too few for thresholds with so many digits: N2 in STO-3G at 2.0821 bohr, RHF, CCSD, all electrons, 256 bits, took 354 for the amplitudes and 655 for the multipliers. Another orientation or `symmetry.enabled` changes these numbers. Raise `cc.max_iterations`; it counts for each of the two.
- **Stretched bonds** converge slowly or not at all, and may converge to [another solution](#another-solution). Look at the determinant first: slow convergence can be a sign of a wrong one. If it is right, a larger `cc.max_iterations` can help.

<a id="limits"></a>
## Limits

- One geometry; [`mahoqc-optimize`](mahoqc-optimize.md#optimization-with-cc) and [`mahoqc-frequencies`](mahoqc-frequencies.md#frequencies-with-cc) use the same gradient along a path since part F. No dipole moments or other properties; form them from the density files.
- Real orbitals, the four scalar types, no frozen virtual orbitals, no `closed_shell` for UHF and ROHF. The AO repulsion tensor is resident, as in every program here. The cost grows with the sixth power of the size, for `ccsd(t)` with the seventh.
- **`binary32`** is for tests and small systems. Its default thresholds are $5.1\cdot10^{-5}$ hartree for the response and $4.6\cdot10^{-5}$ for the energy change; those of the amplitudes and the multipliers begin at $5.1\cdot10^{-5}$ and grow with the number of orbitals, $7.6\cdot10^{-5}$ for 20 and $3.8\cdot10^{-4}$ for 100. They do not say how accurate the forces are; compare with binary64.
- **What was tested.** Gradients: molecules of two to six light atoms with at most 48 functions, both models, all three references. No heavier elements, no comparison with another program.
- Nearly dependent bases cost digits of the gradient as for [MP2](mahoqc-mp2-gradient.md#near-dependence).

<a id="memory"></a>
### Memory

`cc.memory_mib` limits the arrays of rank three and four, the amplitude sets and their history of **each phase**, not their sum. It does not count the AO repulsion integrals, SCF data, libraries or the program itself. A limit accepts or refuses before the first iteration and changes no number. A run that `mahoqc-cc` accepts can be refused here: the gradient needs more. MiB in binary64, all electrons active, from the [formulas](../design/cc-gradients.md#memory):

| Functions, pairs | RHF, CCSD | RHF, CCSD(T) | UHF or ROHF, CCSD | UHF or ROHF, CCSD(T) | With order two, CCSD(T): RHF; UHF or ROHF |
| --- | ---: | ---: | ---: | ---: | ---: |
| 24, 5 | 1.5 | 1.8 | 3.8 | 4.8 | 2.7; 5.3 |
| 60, 8 | 27 | 34 | 70 | 95 | 92; 135 |
| 100, 10 | 123 | 164 | 327 | 472 | 670; 914 |

<a id="cc-gradient"></a>
## Gradient of CCSD and CCSD(T)

### Details

<a id="multipliers"></a>
**What is calculated.** After the amplitudes a second set of the same size, the multipliers, is solved from linear equations; with it no derivative of an amplitude is needed. Then follow density matrices, one response equation for the orbitals, and the contraction with derivative integrals. For `ccsd(t)` the triples correction adds a source to the equations of the multipliers and its own parts to the densities. The orbitals always respond; there is no gradient with fixed orbitals.

<a id="two-energies"></a>**Two energies.** The iterations stop at small residuals. The energy of the model that is reported, `cc.ccsd.total` or `cc.triples.total`, then has an error of **first** order in the residuals of the amplitudes and of the determinant. `energy_correction` is this part with the opposite sign, and what is left in `corrected_energy` is of second order. The **gradient** keeps errors of first order in all four residuals: those of the SCF, the amplitudes, the multipliers and the response. In tests with small molecules near equilibrium one threshold at a time was loosened: the largest error of a component was then 0.15 per bohr times the residual of the amplitudes, or 0.12 times that of the multipliers ([record](../verification/cc-gradients.md#part-d-noise)). These are the largest values seen in separate tests, no bounds, and not the error of all residuals together; stretched molecules had larger ones.
Compare forces with differences of `corrected_energy`, and with tight thresholds; report the energy of the model as the CCSD or CCSD(T) energy, as always.

**Thresholds are stopping rules** and no error bounds. Near a point where the equations of the amplitudes become singular a small residual proves nothing about the accuracy.

<a id="another-solution"></a>
**Another solution.** The coupled-cluster equations have many solutions. The iteration starts from zero amplitudes and takes the one that it reaches, which need not be the one that describes the ground state. **No threshold, check or diagnostic of this program can see that it is the wrong one**: every residual is as small, the density matrices give back the energy, and the gradient is the correct derivative of the wrong energy. That is why each run prints a warning.
It happens. N2 in 6-31G at 3.1232 bohr, CCSD, two frozen orbitals, symmetry off, up to 2000 evaluations: with `cc.diis_size` 8 and with 0 every threshold is met, but the energies are 0.31 hartree and the gradients 0.2 hartree/bohr apart, also with thresholds of $10^{-12}$. The cause lies before CCSD: both runs start from the same **wrong determinant**, 0.19 hartree above the one with the occupations of N2 near equilibrium. With these occupations fixed both settings give one energy, below the two others ([record](../verification/cc-gradients.md#n2-determinant)).
What you can do:

- **Check the determinant first.** Along a path `results.energy.total` must not jump, nor, with symmetry on, `results.symmetry.occupations`. [Another SCF state](mahoqc-scf.md#higher-state) is the first thing to exclude; the key `symmetry.occupations` can fix the right one.
- Start at or near the equilibrium geometry and go to stretched geometries in small steps.
- Along such a path compare `corrected_energy`, `singles_norm` and `doubles_norm` of `cc.amplitudes` and of `cc_gradient.multipliers`. A jump, or forces that do not fit to the differences of `corrected_energy`, is a sign of another solution if it stays with smaller steps and tighter thresholds. It is no proof.
- Look at `cc.amplitudes.t1_diagnostic` (RHF) and the largest amplitudes. A [large T1 diagnostic](mahoqc-cc.md#t1), above about 0.02, or doubles near one say that a single determinant is a poor start; then neither the solution nor the method can be trusted without further evidence.
- Repeat a doubtful run with another `cc.diis_size`, with the same determinant (`energy.total`) and the same frozen core. The last digits always differ. A difference is evidence of two solutions only if it stays when `cc_residual` and `cc_energy_change` are tightened in both runs. Equal energies prove nothing.

The stability of the determinant is [not tested](mahoqc-mp2-gradient.md#stability-and-the-response).

**CCSD(T).** The correction is evaluated in semicanonical orbitals, but its gradient contains the full densities inside the occupied and the virtual space, so that equal or nearly equal levels there do no harm. A small gap between occupied and virtual levels does: `smallest_denominator` shows the least one of the triples, and the densities contain its inverse square.

### Derivation

- Multipliers and densities: [`CCG-EQ-005`](../formulation/cc/ccsd-multipliers.md#ccg-eq-005), [`CCG-EQ-006`](../formulation/cc/ccsd-multipliers.md#ccg-eq-006) and [`CCG-EQ-009`](../formulation/cc/ccsd-multipliers.md#ccg-eq-009) to [`CCG-EQ-014`](../formulation/cc/ccsd-multipliers.md#ccg-eq-014), derived [here](../derivations/cc/ccsd-multipliers.md#ccg-eq-101); closed shell from [`CCG-EQ-027`](../formulation/cc/ccsd-multipliers.md#ccg-eq-027) on.
- Triples: [`CCG-EQ-041`](../formulation/cc/triples-gradient.md#ccg-eq-041) to [`CCG-EQ-058`](../formulation/cc/triples-gradient.md#ccg-eq-058), derived [here](../derivations/cc/triples-gradient.md#ccg-eq-131).
- Response: [`RSP-EQ-029`](../formulation/gradients/orbital-response.md#rsp-eq-029), [`RSP-EQ-030`](../formulation/gradients/orbital-response.md#rsp-eq-030) and, for ROHF, [`RSP-EQ-016`](../formulation/gradients/rohf-response.md#rsp-eq-016). Gradient [`CCG-EQ-064`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-064), corrected energy [`CCG-EQ-067`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-067).
- Design: [program](../design/cc-gradients.md#program), [order of the calculation](../design/cc-gradients.md#cc-run), [memory](../design/cc-gradients.md#memory).

### Basis

Derivatives of coupled-cluster energies with one set of multipliers: [Salter et al. (1989)](../references/bibliography.md#salter-1989), DOI 10.1063/1.456069. Open-shell CCSD gradients: [Gauss et al. (1991)](../references/bibliography.md#gauss-stanton-bartlett-1991), DOI 10.1063/1.460915. CCSD(T): [Scuseria (1991)](../references/bibliography.md#scuseria-1991), DOI 10.1063/1.460359, [Watts et al. (1992)](../references/bibliography.md#watts-1992), DOI 10.1016/0009-2614(92)87036-O, and for ROHF [Watts et al. (1993)](../references/bibliography.md#watts-1993), DOI 10.1063/1.464480. Contraction with integrals over basis functions: [Hald et al. (2003)](../references/bibliography.md#hald-2003), DOI 10.1063/1.1531106.
Verification: [gradient against differences of energies](../verification/cc-gradients.md#part-d-slopes), [program](../verification/cc-gradients.md#part-e-results).

<a id="cc-density-matrices"></a>
## Density matrices of CCSD and CCSD(T)

### Details

**Two kinds.** *Relaxed* matrices are the derivatives of the energy with respect to one- and two-electron operators that are added to the Hamiltonian, with the orbitals and the frozen core following. Use these for properties, for example a dipole moment. *Unrelaxed* matrices keep the orbitals fixed; for CCSD they are the expectation values between the left and the right coupled-cluster state, symmetrized. Some texts call densities relaxed when only the amplitudes respond; here relaxed always means the response of the **orbitals**.

**What they contain.** All retained orbitals and **all** electrons, frozen ones too, over the coefficient files named in `frame`. For ROHF these are the common orbitals of both spins, and a frozen orbital is in general [no column](mahoqc-mp2-gradient.md#mp2-density-matrices) of the file. $\gamma^{P}_{Q}$ has the creation index above, and $E=E_{\mathrm{nuc}}+\sum h_{PQ}\gamma^{P}_{Q}+\tfrac14\sum\langle PQ\Vert RS\rangle\Gamma^{PQ}_{RS}$ over spin orbitals. The relaxed pair gives `corrected_energy`, the unrelaxed one the energy of the model plus `energy_correction.amplitudes`; `order_two` shows both.

**What they are not.** They are derivatives of an energy and in general not the matrices of a wave function. For two active electrons the converged unrelaxed pair is that of full CI in the space of the active orbitals; without a frozen core the relaxed pair is the same.

- An occupation can lie outside the range from 0 to 1 (2 for the sum). In the relaxed matrix a frozen core alone causes it: water in the sample has 2.00000013. That is no sign of an error.
- Tracing an index of the *same* spin out of $\Gamma$ gives $(N_\sigma-1)\gamma$ for CCSD, unrelaxed, and also relaxed if no core is frozen. [Another term](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-070) can be added by the triples in both pairs, and by the response of a frozen core in the relaxed one. For `ccsd(t)` `whole_trace` can therefore differ from $N(N-1)$; without a possible triple excitation it does not.
- With one beta electron the block of two beta indices can be nonzero.

<a id="checks"></a>
**Checks.** Every run compares identities and prints value and limit in `density.checks`. A failed one is an error: a fault or lost digits, never a property of the molecule.

| `check` | Compares |
| --- | --- |
| `trace`, `occupations` | Traces of the corrections with zero; sums of the natural occupations with the numbers of electrons |
| `energy_one` | The densities and an intermediate of the gradient with the correlation energy, both models |
| `partial_trace`, `energy_two` | The traces of $\Gamma$ over one index with $\gamma$; the energy from the matrices with its target |

These identities hold for **any** amplitudes and multipliers. A passed check says nothing about whether the equations were solved, which the two residuals show, nor about [which solution](#another-solution) it is. In `binary32` the limits are wide.

### Derivation

[`CCG-EQ-061`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-061) to [`CCG-EQ-063`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-063), [`CCG-EQ-068`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-068) to [`CCG-EQ-070`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-070), derived [here](../derivations/gradients/coupled-cluster-gradients.md#gradient-checks). [Design](../design/cc-gradients.md#order-one) with the [limits of all checks](../design/cc-gradients.md#checks).

### Basis

Densities of coupled-cluster energies as derivatives: [Salter et al. (1989)](../references/bibliography.md#salter-1989), DOI 10.1063/1.456069, and for CCSD(T) [Watts et al. (1993)](../references/bibliography.md#watts-1993), DOI 10.1063/1.464480. The choice of the matrix of order two is one of this project. [Verification](../verification/cc-gradients.md#part-e-results) against an independent program with exact numbers and as derivatives of the energy; there is no comparison with another quantum chemistry program.
