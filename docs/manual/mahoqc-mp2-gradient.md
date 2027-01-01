# `mahoqc-mp2-gradient`

Verified at M11

Run an RHF, UHF or ROHF calculation, add the second-order energy of [`mahoqc-mp2`](mahoqc-mp2.md), and give the analytic nuclear gradient of the sum and its one- and two-particle density matrices, all at one geometry.

**Status.** The program was written in M10 part D by an AI agent (2026-12-29). Its numbers were tested against exact reference values, against differences of energies with 512 bits and, the gradients, [against another program](#compared-with). The owner [accepted the gradients](../verification/mp2-gradients.md#part-d-acceptance) of RHF, UHF and ROHF on 2026-12-29 and the density matrices on 2026-12-30.

- `results.gradient` is the derivative of $E_{\mathrm{HF}}+E^{(2)}$. For ROHF $E^{(2)}$ contains the singles.
- `results.mp2.total` is the number that `mahoqc-mp2` prints. `results.mp2_gradient.corrected_energy` is the energy that [goes with the gradient](#second-order-gradient). They differ in the last digits.
- `results.energy`, `results.densities` and `results.spin_squared` stay those of the reference determinant.

## Usage

Run `mahoqc-mp2-gradient input.json > result.json`, or supply JSON on standard input. In a writable directory with the installed programs on `PATH`:

```bash
mahoqc-mp2-gradient - > result.json <<'JSON'
{
  "schema": {"name":"mahoqc-input", "version":2},
  "system": {"charge":0, "multiplicity":1, "geometry":{"unit":"bohr", "atoms":[
    {"element":"H", "position":[0,0,0]}, {"element":"H", "position":[0,0,1.4]}]}},
  "method":{"name":"rhf"}, "basis":{"name":"sto-3g"},
  "mp2_gradient":{"density":{"max_order":2, "write":["relaxed_mo", "two_particle_relaxed"]}},
  "numerics":{"scalar_type":"binary64"}, "output":{"prefix":"h2"}
}
JSON
```

The energy is -1.11671432517577 hartree for the reference and -1.12987219522200 with the second order; the force on the second atom along $z$ is $-0.0160939006937$ hartree/bohr (`gradient` is the derivative, $+0.0160939006937$).
Both matrices are in files, `h2.mp2_rdm1_relaxed.bin` and `h2.mp2_rdm2_relaxed.bin`; [below](#reading-the-files) a short program reads them. Leave `mp2_gradient` out for the gradient alone. Two [samples](../../samples/M000010/README.md) are ready to copy: the [gradient of water](../../samples/M000010/mp2-grad-water/README.md) with a frozen core and a density file, and the [density matrices of NH2](../../samples/M000010/mp2-grad-nh2-density/README.md) for ROHF. The [regression cases](../../regressions/M000010/README.md#gradients) have stored results, four of them total energies of another program.

<a id="input"></a>
## Input

The [SCF input](mahoqc-scf.md#input) for one function kind, `mp2` as for [`mahoqc-mp2`](mahoqc-mp2.md#input), and `mp2_gradient`. With `method.correlation` `"mp2"` [`mahoqc-optimize`](mahoqc-optimize.md#input) and [`mahoqc-frequencies`](mahoqc-frequencies.md#input) accept both sections too, without `density`; this program refuses `method.correlation`.

| Key | Type and default | Values |
| --- | --- | --- |
| `mp2` | object, optional | `mp2.frozen_core` and `mp2.memory_mib` |
| `mp2.frozen_core` | integer, 0 | Zero through the smaller spin population: this many lowest occupied orbitals **of each spin** are frozen, for ROHF [semicanonical ones](mahoqc-mp2.md#rohf-second-order-energy) |
| `mp2.memory_mib` | integer, 512 | 1 through 8796093022207 MiB, for [each phase](#memory) apart |
| `mp2_gradient` | object, optional | Omit or use `{}` for all defaults |
| `mp2_gradient.max_iterations` | integer, 200 | At least 1. Steps of the solver of the response equation |
| `mp2_gradient.density` | object, optional | `mp2_gradient.density.max_order` and `mp2_gradient.density.write` |
| `mp2_gradient.density.max_order` | integer, 1 | 1 or 2. With 2 both matrices of order two are made and checked, also if none is written |
| `mp2_gradient.density.write` | array of strings, empty | Distinct names of [files](#files): `unrelaxed_mo`, `relaxed_mo`, `relaxed_ao`, `energy_weighted_ao`, and with `max_order` 2 `two_particle_unrelaxed`, `two_particle_relaxed` |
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
| `numerics.thresholds.mp2_response` | positive finite real, $8e^{3/4}$ hartree ($1.5\cdot10^{-11}$ in binary64) | Largest residual of the response equation. $e$ is the spacing of the type at one. Other names, among them `numerics.thresholds.mp2` and `numerics.thresholds.mp2_gradient`, are refused |
| `output.directory`, `output.prefix`, `output.inline_limit` | string, string, nonnegative integer | [Common defaults](input-document.md#output). On standard input a prefix is needed, since the SCF always writes files |

**A loose threshold does not loosen a test.** The energy, the response and their checks use the stricter one of the requested and the default value of `energy_change`, `orbital_gradient` and `mp2_response`. With a larger value the run succeeds with the same limits if the iteration went below them anyway, and otherwise ends in an error. Smaller values tighten the calculation.

<a id="replay"></a>
### Replay

The echo `input` is complete, defaults included. To repeat a run save it as JSON in the original input directory and run that file, with the `guess_coefficients_` copies in `output.directory`; results and files are then the same bits in the same numerical context. The rules are those of the [SCF archive](mahoqc-scf.md#restart-archive) and of [`mahoqc-mp2`](mahoqc-mp2.md#input). **An output of this program is no restart file**, for itself or for another program.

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

Version 3, `provenance.program` = `mahoqc-mp2-gradient`. `results` has the [SCF results](mahoqc-scf.md#output) and then, in this order:

| Member | Content |
| --- | --- |
| `mp2` | The [member of `mahoqc-mp2`](mahoqc-mp2.md#output), bit for bit for the same input |
| `geometry` | The geometry of the calculation in bohr, projected with symmetry on |
| `gradient` | $[3,N_{\mathrm{nuc}}]$, `hartree_per_bohr`: derivative of the energy, not the force |
| `gradient_terms.hartree_fock` | `nuclear_repulsion`, `one_electron`, `two_electron`, `overlap`, `truncation` and their sum `total`, bit for bit those of [`mahoqc-scf-gradient`](mahoqc-scf-gradient.md#output) |
| `gradient_terms.correlation` | `one_electron`, `two_electron_separable`, `two_electron_nonseparable`, `overlap`, `truncation`. The ten terms add up to `gradient` |
| `gradient_diagnostics` | [Members of `mahoqc-scf-gradient`](mahoqc-scf-gradient.md#output), here of the total |
| `mp2_gradient` | The table below |

| Member of `mp2_gradient` | Content |
| --- | --- |
| `energy_correction` | $E_{\mathrm{rc}}-E_{\mathrm{raw}}$, hartree: it removes the error of $E_{\mathrm{raw}}$ that is of **first** order in the residual of the SCF ([two energies](#two-energies)). Formed directly and not as a difference of the two totals, whose last digits can hide it |
| `corrected_energy` | $E_{\mathrm{rc}}$, hartree: `mp2.total` plus that number |
| `condition_residual` | Largest occupied–virtual element of the Fock matrices, for ROHF of the conditions of the determinant, hartree. Zero at an exact solution. The gradient has an error of first order in it, whose size depends on the molecule |
| `response` | `unknowns`, `iterations`, `residual_checks` (counts); `residual`, largest element of the recomputed remainder, hartree; `max_multiplier`, the largest element of the solution, dimensionless; `negative_curvature_observed`, `near_singular_observed`; `stability`, always `not_tested` ([meaning](#stability-and-the-response)) |
| `density.max_order` | As requested |
| `density.frame` | `alpha`, `beta`: the coefficient file to which the matrices of a spin refer, `coefficients_spatial` for both with RHF and ROHF; `orbitals`, their number |
| `density.natural_occupations` | `unrelaxed` and `relaxed`, each with `spin_summed` and, for UHF and ROHF, `alpha` and `beta`: decreasing lists, dimensionless |
| `density.species_defect` | Largest elements between inequivalent species of $D^{(0)}$, $D$ (`unrelaxed`, `relaxed`, dimensionless) and of the energy-weighted matrix (`energy_weighted`, hartree). Null with symmetry off |
| `density.order_two` | Null with `max_order` 1; otherwise for `unrelaxed` and `relaxed` the `energy` formed from the matrices and its `target`, hartree, and the `whole_trace` $\sum_{PR}\Gamma^{PR}_{PR}$, dimensionless |
| `density.checks` | [One record for each comparison](#checks): `check`, `matrix`, `spin`, `removed_spin`, `part`, `value`, `limit`. Both numbers are in hartree for `theta_trace`, `energy_one` and `energy_two` and dimensionless otherwise. What does not apply is null |
| `density.side_cars` | The descriptions of the [files](#files) by their names in `write`; `relaxed_ao` is an object with the descriptions `total` and, for UHF and ROHF, `alpha` and `beta` |
| `memory` | `phases`: `energy`, `densities`, `contraction`, `order_two`, each with `minimum_bytes` and `planned_bytes`; `peak_payload_bytes`, the largest planned number |

`thresholds` adds to those of `mahoqc-mp2`: `gradient_symmetry`, the [gate of the covariance](#covariance-gate) of `gradient`, hartree/bohr; `mp2_response`, the value in effect, hartree; `mp2_response_resolution`, dimensionless; `mp2_density`, the limits of `checks` in the same order with their names and units.
The resolution belongs to the response equation as the solver scales it, by the differences of orbital energies, each at least 0.1 hartree, so that the eigenvalues of its matrix have no unit. Eigenvalues nearer to zero than this number are not reported as negative. It is a setting of the solver and no bound for a curvature of the molecule.

<a id="files"></a>
### Files

Only on request, and always as files, whatever `output.inline_limit` says. All contain the part of the determinant.

| Name in `write` | Quantity in the file name | Content |
| --- | --- | --- |
| `unrelaxed_mo`, `relaxed_mo` | `mp2_rdm1_unrelaxed`, `mp2_rdm1_relaxed` | $\gamma$ over the orbitals of `frame`, [packed](../design/side-car-format.md#rdm-spin-blocks), order 1: beta block, then alpha |
| `relaxed_ao` | `density_mp2_relaxed_total`; for UHF and ROHF also `density_mp2_relaxed_alpha`, `density_mp2_relaxed_beta` | $\gamma$ over basis functions, $[K,K]$: the sum of both spins and, with these two methods, each spin. There is no file of the spin density: subtract beta from alpha |
| `energy_weighted_ao` | `density_mp2_energy_weighted` | Whole energy-weighted matrix, $[K,K]$, hartree |
| `two_particle_unrelaxed`, `two_particle_relaxed` | `mp2_rdm2_unrelaxed`, `mp2_rdm2_relaxed` | $\Gamma$, packed, order 2. The size grows with the fourth power of the orbitals: 73 MiB in binary64 for 60 |

No final name is touched before every check of the run has passed and every density file is complete. A failure before that leaves files of an earlier run as they were.
Then the density files get their names in the order of the table, and after them the copies of the guess of a restart and the files of the SCF are written one by one ([order for all programs](outputs.md#publication-order)). **Any failure after the first final name** leaves the files that already have theirs, although the run ends in an error. This holds without density files too: with an empty `write` the copy of the guess or the coefficients can stay. Each file is complete, but they do not belong to a successful run and can stand beside files of an earlier one. Use files of a successful output alone; it has their checksums.

<a id="reading-the-files"></a>
### Reading the files

An element of the packed matrix of order $k$ is $\Gamma^{PQ}_{RS}$ with the creation pair $PQ$ first. Of a symmetric block only $i\le j$ is stored, as element $i+j(j+1)/2$. The [format](../design/side-car-format.md#rdm-spin-blocks) numbers the pairs. After the run above this program, Python without packages, gives densities over functions and one element of order two:

```python
import json
from array import array

results = json.load(open("result.json"))["results"]
density = results["mp2_gradient"]["density"]


def numbers(description):
    values = array("d")  # binary64 on a little-endian computer
    with open(description["file"], "rb") as file:
        values.frombytes(file.read())
    return values


def triangle(values, first, i, j):
    """Element (i, j) of a packed symmetric block that begins at `first`."""
    i, j = min(i, j), max(i, j)
    return values[first + i + j * (j + 1) // 2]


n = density["frame"]["orbitals"]
one = numbers(density["side_cars"]["relaxed_mo"])
length = n * (n + 1) // 2  # beta block first, then alpha
gamma = {"beta": lambda p, q: triangle(one, 0, p, q), "alpha": lambda p, q: triangle(one, length, p, q)}

block = results["orbitals"]["spatial"]["coefficients"]  # for UHF alpha and beta, see `frame`
k, c = block["shape"][0], numbers(block)


def over_functions(spin, m, v):
    return sum(c[m + k * p] * gamma[spin](p, q) * c[v + k * q] for p in range(n) for q in range(n))


print("gamma(0,0), alpha", gamma["alpha"](0, 0))
print("total", over_functions("alpha", 0, 1) + over_functions("beta", 0, 1))
print("spin ", over_functions("alpha", 0, 1) - over_functions("beta", 0, 1))

# Order two: the block of one alpha and one beta index begins after that of two beta indices.
two = numbers(density["side_cars"]["two_particle_relaxed"])
pairs = n * (n - 1) // 2
first = pairs * (pairs + 1) // 2
print("excitation", triangle(two, first, 0 + n * 0, 1 + n * 1))
```

It prints 0.994730405106194, 0.5840136111333183, 0.0 and -0.07259197540917275. The last number is $\Gamma^{0\alpha,0\beta}_{1\alpha,1\beta}$, the only double amplitude $t=(01|01)/(2\epsilon_0-2\epsilon_1)$ of H2 in this basis, and the first one is $1-t^2$.
Total and spin density are the sum and the difference of the two spins; the files of `relaxed_ao` hold the total and, for UHF and ROHF, the density of each spin ready made, but not the spin density. For UHF orbital $p$ is another function in each spin: take alpha indices with `coefficients_alpha` and beta indices with `coefficients_beta`, also in $\Gamma^{\alpha\beta}$.
For `binary128` a reader of that encoding is needed, for `mpfr` the files are text.

<a id="warnings-errors-and-exit-status"></a>
## Warnings, errors and exit status

| Warning | When |
| --- | --- |
| Those of the [SCF](mahoqc-scf.md#warnings-errors-and-exit-status), for ROHF the two of [`mahoqc-mp2`](mahoqc-mp2.md#warnings-errors-and-exit-status), those of the [gradient](mahoqc-scf-gradient.md#warnings-errors-and-exit-status) for the total | As there, with [these gates](#force-and-torque-gates) |
| `stability of the RHF solution was not tested`, `UHF`, `ROHF` likewise | Always |
| `Negative curvature was observed in the response equation: the Hartree-Fock solution appears not to be a minimum.` | Observed by the solver |
| `The response appears nearly singular. Relaxed density matrices and natural occupations may be nonunique or inaccurate. A small residual does not establish the accuracy of the forces.` | Observed by the solver |

Occupations outside the range of a state give no warning.

<a id="force-and-torque-gates"></a>
**Gates of the net force and torque,** with MP2 and with [coupled cluster](mahoqc-cc-gradient.md). $\tau_{\mathrm{sym}}$ in both is the part for rounding alone, the first term of the [gate of the covariance](#covariance-gate), and not the number in `thresholds.gradient_symmetry`. In the gate of the torque $r$ is the sum of the residuals of the last SCF iteration and of the response, with coupled cluster also of the amplitudes (`amplitude_residual`) and of the last evaluation of the multipliers, zero without an excitation.

Exit 0 on success, 1 on [error](outputs.md#error-documents), without results. An error leaves no new file, unless it comes [after the first file has its final name](#files), be it a density file, a copy of the guess or a file of the SCF. Errors come in this order; those of the SCF, of `mahoqc-mp2` and of `mahoqc-scf-gradient` keep their texts.

| Condition | Kind | Location |
| --- | --- | --- |
| Input as for `mahoqc-scf`; `mp2` or `mp2_gradient` is no object | `invalid_input` | At the key |
| `mp2`, then `mp2_gradient`: unknown key, value out of range, unknown or repeated name in `write`, a file of order two with `max_order` 1 | `invalid_input` | At the key or element, for example `mp2_gradient.density.write[1]` |
| `mp2_response` not positive | `invalid_input` | `numerics.thresholds.mp2_response` |
| Guess, SCF | As `mahoqc-scf` | |
| Reference, gaps and core | As [`mahoqc-mp2`](mahoqc-mp2.md#warnings-errors-and-exit-status) | |
| The size of a phase is not representable: too many orbitals | `unsupported` | null |
| `MP2 <phase> phase needs at least <n> bytes`: energy, densities, contraction or order-two, the largest one | `invalid_input` | `mp2.memory_mib` |
| Arithmetic of the energy and of the densities | `numerical_failure` | null |
| Checks of the unrelaxed matrices, `species`, `trace`, `theta_trace`, `energy_one`: `MP2 density check <name>, <matrix>, ...: value=<v> must be at most <l>` ([meaning](#checks)) | `numerical_failure` | null |
| `Orbital response: ... did not converge ...` after `mp2_gradient.max_iterations` steps: raise it | `not_converged` | null |
| The response solver did not reach the threshold, or invalid arithmetic in it | `numerical_failure` | null |
| Checks of the relaxed matrices, `trace`, `energy_one`, then `occupations` of both, with the text above | `numerical_failure` | null |
| A term of the gradient not finite, a gap in the overlap spectrum, the covariance defect above its gate | `numerical_failure` | null, as `mahoqc-scf-gradient` |
| With `max_order` 2: `partial_trace` and `energy_two` of the unrelaxed matrix, its file, then the same for the relaxed one, with the text above | `numerical_failure`; for a file as below | null |
| A file without a name: standard input without a prefix | `invalid_input` | `output.prefix` |
| A file cannot be written or renamed | `io_failure` | `output.directory` |

<a id="limits"></a>
## Limits

- One geometry. [`mahoqc-optimize`](mahoqc-optimize.md#optimization-with-mp2) and [`mahoqc-frequencies`](mahoqc-frequencies.md#frequencies-with-mp2) use the same gradient at many. No dipole moments or other properties; form them from the density files.
- Real orbitals, the four scalar types, no scale factors, no frozen virtual orbitals. The AO repulsion tensor is resident, as in every program here.
- <a id="near-dependence"></a>**Nearly dependent bases.** With large orbital coefficients digits are lost, and more of them in the gradient than in the energy.
  Six hydrogen atoms in a chain in cc-pVDZ, condition number of the overlap $10^6$, binary64: the energy is right to $10^{-12}$ hartree, the gradient to $10^{-10}$ hartree/bohr. With symmetry on the program refused this run with four of five kernels of the BLAS library that were tried on one computer, because its gradient missed the symmetry by $10^{-11}$ to $8\cdot10^{-11}$, above the [gate of the covariance](#covariance-gate) of $7\cdot10^{-12}$; with the fifth it passed, since the rounding depends on the kernel. **With symmetry off it prints the gradient, and nothing warns**.
  Four hydrogen atoms 0.4 to 0.6 bohr apart with one $s$ function each lose more: energies are wrong by $10^{-11}$ hartree, and the checks `theta_trace` and `energy_one` refuse the run ([numbers and cause](../verification/mp2-gradients.md#part-d-near-dependence)).
  What helps: a larger `overlap_eigenvalue`, which drops the nearly dependent combinations; or a wider scalar type, which gives better numbers but does not make a run pass that `theta_trace` or `energy_one` refuses, since their limits shrink with the type. The eigenvalues are in `orthogonalization`; repeat a run with a condition number above $10^4$ in a wider type if the last digits matter.
- **`symmetry_defect` with symmetry off** is no measure of the accuracy. The program still looks for the group of the positions, within `symmetry_distance`, but does not correct them, so that the number contains the distortion of the input: positions rounded in the 12th digit give about $10^{-12}$ hartree/bohr.
- <a id="covariance-gate"></a>**`The gradient symmetry defect ... exceeds the gate`.** With symmetry on, the part of the gradient that does not have the symmetry of the molecule must not exceed $256\,e\max(1,g_{\mathrm{scale}})+5\,s$ in hartree/bohr, the number in `thresholds.gradient_symmetry` (the first term at most $4e^{1/2}$, as in [`mahoqc-scf-gradient`](mahoqc-scf-gradient.md#output)). Here $e$ is the machine epsilon, $g_{\mathrm{scale}}$ is `term_scale` and $s$ the `residual` of the response, whose factor 5 is per bohr. The first term is for rounding, the second for the response equation, which is solved only to `mp2_response` and whose remainder does not have the symmetry. The Hartree–Fock part is tested before, by its own gate without the second term, and the same text reports it.
  Molecules with a small curvature need the second term: NO2 in 6-31G has defects of up to $4\cdot10^{-11}$ hartree/bohr with the default threshold, and this gate refused none of about 1,000 runs.
  If a run is refused, repeat it with a smaller `mp2_response`, for example $10^{-13}$ in binary64. This lowers the gate as well, but a defect that comes from the response falls with it: that of NO2 to $5\cdot10^{-13}$ or less, a third of the gate. If the run is still refused, rounding is the likely cause: see [nearly dependent bases](#near-dependence).

<a id="memory"></a>
### Memory

`mp2.memory_mib` limits the arrays of rank three and four of each phase, not their sum over the phases. It does **not** count the AO repulsion integrals, matrices, SCF data, libraries or the program itself. A limit accepts or refuses and changes no digit of energies, gradient, densities or files, only `batch_width`, `peak_payload_bytes` and `memory`. A run that `mahoqc-mp2` accepts can be refused here. The packed matrix makes order two the largest phase in most runs that ask for it: about 2 MiB for 24 orbitals and 580 MiB for 100 in binary64. With many basis functions for few retained orbitals another phase can need more; `memory` lists all four.

<a id="second-order-gradient"></a>
## Second-order gradient

### Details

**Which energy.** For RHF and UHF conventional MP2, for ROHF the [second-order energy](mahoqc-mp2.md#rohf-second-order-energy) in semicanonical orbitals with singles. The frozen core is that of the energy; the gradient contains the response of the cut.

<a id="two-energies"></a>**Two energies.** An SCF stops at a finite residual $r$, and the response equation at a residual $s$. The energy $E_{\mathrm{raw}}$ of that determinant is `mp2.total`. Its error is of **first** order in $r$, and `energy_correction` is this first-order part with the opposite sign. What is left in $E_{\mathrm{rc}}$ is of second order, $r^2$ and $r\,s$, if the solution is a regular one, that is, no direction has nearly zero curvature. The **gradient** keeps errors of first order in $r$ and in $s$. In every case the factors depend on the molecule and grow where the response matrix is nearly singular; nothing in the output is a bound.
For example LiH at 3 bohr in RHF/STO-3G: `condition_residual` $3\cdot10^{-13}$ and `energy_correction` $1.3\cdot10^{-14}$ hartree, first order times a small factor, and not $10^{-25}$.
Compare forces with differences of `corrected_energy`, and with tight thresholds. In a series of calculations report `mp2.total` as the MP2 energy, as always.

**Response.** The orbitals follow the nuclei. Their effect is one linear equation for all nuclei, solved by the iterative solver with `mp2_response` and `max_iterations`; `iterations` 0 means that the right-hand side was already below the threshold.

<a id="stability-and-the-response"></a>
**Stability and the response.** *The program does not test whether the SCF solution is stable.* `stability` is `not_tested` in every output, and a warning says so. The solver reports what it happens to see on its way: `negative_curvature_observed` means that a direction was found in which the Hartree–Fock energy falls, so that the solution is no minimum; `near_singular_observed` means a direction with nearly no curvature, along which relaxed densities are hardly determined.
**`false` means only that nothing was seen. A missing warning does not mean that the solution is stable.** The solver looks only in directions that the right-hand side reaches. With symmetry on it can miss an instability that breaks the symmetry; it can also meet one, since rounding brings in small parts without the symmetry. N2 at 4 bohr in RHF/6-31G shows a negative curvature with `symmetry.enabled` false and none with true.
At a saddle point the gradient is still the derivative of that solution.

**A small `residual` proves neither accurate forces nor a unique density.** If the response matrix is nearly singular a small remainder allows a large error. In a doubtful case run again with `orbital_gradient`, `energy_change` and `mp2_response` a hundred times smaller, or with a wider scalar type, and compare; and try other starting orbitals or occupations.

**What the diagnostics test.** The net force vanishes for any density matrices, right or wrong: it is **no check of the densities**. The covariance gate with symmetry on tests only the part of the total gradient that does not have the symmetry of the molecule; an error with that symmetry passes, and so does one below the [gate](#covariance-gate).

<a id="gradient-verification"></a>
### Derivation

- Densities: [`MPG-EQ-002`](../formulation/mp2/mp2-densities.md#mpg-eq-002) to [`MPG-EQ-010`](../formulation/mp2/mp2-densities.md#mpg-eq-010).
- Response: [`RSP-EQ-005`](../formulation/gradients/orbital-response.md#rsp-eq-005) and [`RSP-EQ-011`](../formulation/gradients/orbital-response.md#rsp-eq-011) (the correction of the energy) for RHF and UHF, [`RSP-EQ-016`](../formulation/gradients/rohf-response.md#rsp-eq-016) and [`RSP-EQ-019`](../formulation/gradients/rohf-response.md#rsp-eq-019) for ROHF.
- Gradient: [`RSP-EQ-020`](../formulation/gradients/correlated-gradients.md#rsp-eq-020) to [`RSP-EQ-026`](../formulation/gradients/correlated-gradients.md#rsp-eq-026), derived in [correlated gradients](../derivations/gradients/correlated-gradients.md#rsp-eq-121). The Hartree–Fock part is [`GRD-EQ-005`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-005).
- Design: [program](../design/mp2-gradients.md#mp2-gradient-program), [response](../design/mp2-gradients.md#response) and [ROHF](../design/mp2-gradients.md#rohf-response), [contraction](../design/mp2-gradients.md#contraction).

### Basis

Derivatives of the MP2 energy: [Pople et al. (1979)](../references/bibliography.md#pople-1979), DOI 10.1002/qua.560160825. One response equation for all nuclei: [Handy and Schaefer (1984)](../references/bibliography.md#handy-schaefer-1984), DOI 10.1063/1.447489. MP2 gradients: [Handy et al. (1985)](../references/bibliography.md#handy-1985), DOI 10.1016/0009-2614(85)87031-7. Orbital response in the density: [Salter et al. (1987)](../references/bibliography.md#salter-1987), DOI 10.1016/0009-2614(87)80093-3; frozen orbitals: [Rice et al. (1986)](../references/bibliography.md#rice-1986), DOI 10.1063/1.451253. ROHF: [Lauderdale et al. (1992)](../references/bibliography.md#lauderdale-1992), DOI 10.1063/1.463664. Solver: [Paige and Saunders (1975)](../references/bibliography.md#paige-saunders-1975), DOI 10.1137/0712047.
Verification: [gradient against differences of energies](../verification/mp2-gradients.md#part-c-step-2), [program](../verification/mp2-gradients.md#part-d-step-2).

<a id="compared-with"></a>
**Compared with** PySCF 2.15.1 as a black box ([record](../verification/mp2-gradients.md#part-d-step-3), 2026-12-29), binary64, all electrons and a frozen core, molecules of two to four atoms:

- ROHF: NH2, CH2 and O2 against difference quotients of its total energies. Largest difference of a component $9\cdot10^{-10}$ hartree/bohr with a step of 0.005 bohr, where the error of the formula is estimated as $8\cdot10^{-10}$, and $4\cdot10^{-10}$ with 0.0025 bohr.
- RHF and UHF: water, ammonia, OH and NH2 against its analytic gradient, largest difference $6\cdot10^{-9}$; water and NH2 also against quotients of its energies, $3\cdot10^{-10}$ and $5\cdot10^{-11}$ with the two steps.
- Total energies agree within $2\cdot10^{-12}$ hartree, provided that both programs use **the same basis data**: with its own data for 6-31G and 6-31G\* the energies of these ROHF molecules change by up to $6\cdot10^{-8}$ hartree.

Density matrices, dropped modes and molecules of more than 18 functions were not compared.

<a id="mp2-density-matrices"></a>
## Density matrices of the second-order energy

### Details

**Definition.** The matrices are derivatives of $E_{\mathrm{HF}}+E^{(2)}$ with respect to one- and two-electron operators that are added to the Hamiltonian. The *unrelaxed* ones keep the orbitals fixed. The *relaxed* ones let the orbitals follow, frozen ones included; they give properties as derivatives of the energy, for example a dipole moment.
Some texts call densities relaxed when only the amplitudes of a coupled-cluster state respond. Here relaxed always means the response of the **orbitals**.

**What they contain.** All retained orbitals and **all** electrons, frozen ones too. $\gamma^{P}_{Q}$ has the creation index above. $\Gamma^{PQ}_{RS}$ is normalized so that $E=E_{\mathrm{nuc}}+\sum h_{PQ}\gamma^{P}_{Q}+\tfrac14\sum\langle PQ\Vert RS\rangle\Gamma^{PQ}_{RS}$ over spin orbitals; for the determinant alone $\Gamma^{0\alpha,0\beta}_{0\alpha,0\beta}=1$ if both orbitals are occupied, for H2 above it is $1-2t^2$. `order_two` compares this energy with `mp2.total` for the unrelaxed and with `corrected_energy` for the relaxed pair.

**Orbitals.** They refer to the coefficient files of the same output, named in `frame`. For ROHF these are the common orbitals of both spins, whereas the energy uses semicanonical ones: a frozen orbital of ROHF is in general **no column** of the file, and then no row of $\gamma$ is exactly that of a frozen orbital. Only in special cases, for example a single occupied orbital of its species, the two agree.

**What they are not.** They are not the matrices of a wave function.

- An occupation can be slightly above one (two for the sum) or below zero. In the relaxed matrix a frozen core alone can cause it ([why](../formulation/mp2/mp2-density-matrices.md#mpg-eq-020)): O2 as ROHF in STO-3G with two frozen orbitals has 1.00038 for one spin. That is no sign of an error.
- Tracing an index of the *same* spin out of $\Gamma$ does not give a multiple of $\gamma$, but [an additional term](../formulation/mp2/mp2-density-matrices.md#mpg-eq-015); an index of the other spin does.
- With one beta electron the block of two beta indices **can be nonzero**, and is if this electron is correlated. A reader that skips it, as is right for the matrices of [`mahoqc-ci`](mahoqc-ci.md#density-files), can get a wrong energy.
- `spin_squared` is that of the reference determinant, not of these matrices.

<a id="checks"></a>
**Checks.** Every run compares identities that hold for any molecule, and prints value and limit in `density.checks`. A failed one is an error. It means a fault or lost digits, for example in a [nearly dependent basis](#near-dependence), and never a property of the molecule.

| `check` | Compares |
| --- | --- |
| `species` | Elements of the unrelaxed matrix that symmetry forbids with zero, `within` the occupied and the virtual space and `between` them (ROHF) |
| `trace`, `occupations` | Traces of the corrections with zero; sums of the natural occupations with the numbers of electrons |
| `theta_trace`, `energy_one` | Traces of an intermediate and the sum of density times Fock matrix with the energies of `mp2` |
| `partial_trace`, `energy_two` | The traces of $\Gamma$ over one index with $\gamma$; the energy from the matrices with its target |

*A passed check proves little in `binary32`.* Its limits are wider than most errors would be: with **all** double amplitudes left out of $\Gamma$, every check of order two still passes in 37 of 46 test runs in binary32, and in the one of 46 in binary64 that has no doubles ([table of what the checks do not see](../verification/mp2-gradients.md#part-d-blind)). Use binary64 to test a result.

### Derivation

[`MPG-EQ-011`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-011) to [`MPG-EQ-020`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-020), derived [here](../derivations/mp2/mp2-density-matrices.md#mpg-eq-111); energy [`MPG-EQ-014`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-014). [Design](../design/mp2-gradients.md#density-matrices) with the [limits of all checks](../design/mp2-gradients.md#density-checks).

### Basis

Densities as derivatives of the energy, with the response of the orbitals: [Salter et al. (1987)](../references/bibliography.md#salter-1987), pp. 62–63, DOI 10.1016/0009-2614(87)80093-3, who call them relaxed, and [Trucks et al. (1988)](../references/bibliography.md#trucks-1988), pp. 360–362, DOI 10.1016/0009-2614(88)80249-5, who call them response densities. The choice of the matrix of order two is one of this project. [Verification](../verification/mp2-gradients.md#part-d-results) against an independent program with exact numbers; there is no comparison with another quantum chemistry program, whose definitions would have to be known.
