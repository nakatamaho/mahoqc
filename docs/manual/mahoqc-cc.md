# `mahoqc-cc`

Verified at M10

Run a fresh RHF, UHF or ROHF calculation and add the CCSD or CCSD(T) correlation energy.
**Read `results.cc.ccsd.total` for CCSD and `results.cc.triples.total` for CCSD(T).**
`results.energy.total` is still the Hartree–Fock energy, and the densities and orbital files
are those of the Hartree–Fock reference.

## Usage

Run `mahoqc-cc input.json > result.json`, or give the JSON on standard input with `-`. For example,
with the installed programs on `PATH`, water in cc-pVDZ with the oxygen 1s orbital frozen:

```bash
mahoqc-cc - > result.json <<'JSON'
{
  "schema": {"name":"mahoqc-input", "version":2},
  "system": {"charge":0, "multiplicity":1, "geometry":{"unit":"bohr", "atoms":[
    {"element":"O", "position":[0,0,0]},
    {"element":"H", "position":[1.43,1.11,0]}, {"element":"H", "position":[-1.43,1.11,0]}]}},
  "method":{"name":"rhf"}, "basis":{"name":"cc-pvdz"},
  "numerics":{"scalar_type":"binary64"}, "output":{"prefix":"water"},
  "cc":{"model":"ccsd(t)", "frozen_core":1}
}
JSON
jq '.results | [.energy.total.value, .cc.ccsd.total.value, .cc.triples.total.value]' result.json
```

This prints about −76.026765, −76.238021 and −76.241059 hartree. Leave `cc` out for CCSD with all electrons.
For an open shell choose `uhf` or `rohf` and the multiplicity; nothing else changes. Four [samples](../../samples/M000009/README.md)
can be copied and run: [RHF](../../samples/M000009/cc-water-rhf/README.md), [frozen core](../../samples/M000009/cc-water-frozen/README.md),
[UHF](../../samples/M000009/cc-nh2-uhf/README.md) and [ROHF](../../samples/M000009/cc-nh2-rohf/README.md).
[`mahoqc-cc --version`](input-document.md#version) prints the version.

<a id="input"></a>
## Input

Use the [SCF input](mahoqc-scf.md#input) with the optional object `cc`. [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md#input) accepts it too.

| Key | Type and default | Values |
| --- | --- | --- |
| `cc` | object, optional | Omit it or use `{}` for all defaults. Unknown keys are refused. |
| `cc.model` | string, `ccsd` | `ccsd`, or `ccsd(t)` for the triples correction as well. |
| `cc.formulation` | string, `auto` | `closed_shell` (RHF only), `spin_orbital` (any reference), or `auto`: closed shell for RHF, spin orbitals for UHF and ROHF. Both give the same energy for RHF; `spin_orbital` takes about three times the memory and is a check. The output names the one that ran, never `auto`. |
| `cc.frozen_core` | integer, 0 | Zero through the smaller spin population. Freezes this many lowest occupied orbitals **of each spin**, [below](#frozen-core). The cut must not split a degenerate level. |
| `cc.max_iterations` | integer, 300 for `mpfr` at every precision, 100 for the other types | At least 2. Counts evaluations of the residual; convergence in the last one is a success. |
| `cc.diis_size` | integer, 8 | 0 through 8 pairs of vectors for the extrapolation; 0 and 1 switch it off. Fewer pairs need less memory and often more iterations. |
| `cc.memory_mib` | integer, 512 | 1 through 8796093022207 MiB (of $2^{20}$ bytes). Limit of the [memory](#memory) of the amplitude calculation, not of the process. |
| `numerics.thresholds.cc_residual` | positive finite real, hartree, $\max(8e^{3/4},32\,e\,n)$ | Norm of the residual must be below it. $n$ is the number of retained orbitals, `results.orthogonalization.retained_count`, frozen ones included. In binary32 the default is 5.13e-5 up to $n=13$ and $3.81\cdot10^{-6}\,n$ from $n=14$; in binary64, binary128 and MPFR(256) it is 1.46e-11, 4.14e-25 and 2.14e-57 for every $n$ that can be calculated. A given value always replaces it. |
| `numerics.thresholds.cc_energy_change` | positive finite real, hartree, $16e^{4/5}$ | Magnitude of the last energy change must be below it. 4.63e-5, 4.80e-12, 1.71e-26 and 6.22e-61. |

There is no object `numerics.thresholds.cc`. $e$ is the [spacing at one](precision.md#the-scalar-types). The other limits follow from the reference and are not input.

| Key of the SCF | Type and default | Values |
| --- | --- | --- |
| `schema.name`, `schema.version` | string, integer, required | `mahoqc-input`, `2` |
| `system.geometry` (`unit`, `atoms` with `element` and `position`, or `file`) | object, required | [Inline atoms or XYZ file](input-document.md#geometry); angstrom unless inline bohr is stated |
| `system.charge`, `system.multiplicity` | integers, required | [Valid spin populations](mahoqc-system.md); RHF requires multiplicity 1 |
| `method.name` | string, required | `rhf`, `uhf` or `rohf`; the correlation model belongs in `cc.model` |
| `method.max_iterations` | integer, 200 | At least 2, for the SCF only |
| `method.guess` | object, core | `method.guess.kind` (required string) is `core` without selectors, or `restart` with exactly one selector |
| `method.guess.file`, `method.guess.record` | string path or object, no default | Successful version-3 `mahoqc-scf` output, or its archived starting data |
| `basis.name` | string, required unless using shells | [Named basis](mahoqc-integrals.md#the-basis-section) |
| `basis.shells` | array, instead of name | Inline shells with `atom`, `angular_momentum`, `exponents`, `coefficients` |
| `basis.functions` | string, `spherical` | `spherical` or `cartesian`, not `both` |
| `symmetry.enabled` | Boolean, true | With false the original geometry is used and no symmetry check is made; then omit the other keys |
| `symmetry.point_group`, `symmetry.subgroup` | string, string or object, absent | [Request projection](symmetry.md#requested-point-group) or [select a subgroup](symmetry.md#subgroup-selection) by name or `symmetry.subgroup.generators` |
| `symmetry.occupations` | array, automatic filling | [Whole-copy counts](symmetry.md#fixed-occupations) with `species`, `alpha`, `beta` |
| `numerics.scalar_type` | string, required | `binary32`, `binary64`, `binary128`, `mpfr` as built; real only |
| `numerics.precision_bits`, `numerics.threads` | integers, 256 and 1 | MPFR only, 256–65536 bits; [backend threads](input-document.md#numerics) as supported |
| `numerics.thresholds.overlap_eigenvalue`, `numerics.thresholds.energy_change`, `numerics.thresholds.orbital_gradient`, `numerics.thresholds.symmetry_distance` | positive finite reals, [SCF defaults](mahoqc-scf.md#input) | Dimensionless, hartree, hartree, bohr. An SCF that ends less converged than these defaults is refused as a reference. |
| `output.directory`, `output.prefix`, `output.inline_limit` | string, string, nonnegative integer | [Common defaults](input-document.md#output): `.`, input stem (supply it on standard input), 1024. The directory must exist. |

### Replay

After a success the echoed `input` has the defaults filled in; only an optional SCF threshold that was not given, `symmetry_distance`, is not added. After an error the echo can be [partial](outputs.md#error-documents); the default of `cc_residual` in particular is known only after the SCF, and an error of the SCF leaves the key out of `input.numerics.thresholds` and of `thresholds`, unless a value was given. After an error in the input itself, for example `cc.frozen_core` out of range, the echo may lack given CC thresholds too, so correct the original input and not the echo. Save the echo as JSON in the original input directory and run it again; keep decimal tokens intact and keep the
archived starting coefficients in `output.directory`. A restart supplies starting orbitals of the SCF only. **A CC output is not a restart file.**
There is no file with all amplitudes, only the [largest ones](#output) in the output, and no restart of the coupled-cluster iteration, which always starts from zero amplitudes.
The archive follows the [SCF contract](mahoqc-scf.md#restart-archive):

| Archive object | Context | Members |
| --- | --- | --- |
| `method.guess.record` | `method.guess` | `method`, `symmetry`, `atoms`, `n_alpha`, `n_beta`, `scalar_type`, `basis`, `inline_shells`, `orbitals` |
| `method.guess.record.atoms[i]` | `atoms` | `atomic_number`, `position` |
| `method.guess.record.atoms[i].position` | `position` | Inline `unit`, `shape`, `values` in bohr, optional `complex`; no side-car `file`, `element_type`, `precision_bits`, `byte_order`, `symmetry` or `sha256` |
| `method.guess.record.orbitals.<spin>` | `orbitals.<spin>` | `occupations`, `coefficients` for spatial, or alpha and beta blocks |
| `method.guess.record.orbitals.<spin>.coefficients` | `coefficients` | `unit`, `shape`, `file`, `element_type`, `precision_bits`, `complex`, `byte_order`, `symmetry`, `sha256` as applicable; inline `values` refused |
| `method.guess.record.symmetry` | `results.symmetry` | `enabled` only when off; otherwise [SCF symmetry results](mahoqc-scf.md#symmetry-results) and archive context: `detected_group`, `requested_group`, `higher_symmetry_unresolved`, `geometry_used`, `center`, `axes`, `symmetrized_geometry`, `displacements`, `max_displacement`, `working_group`, `working_axes`, `selection`, `species`, `blocks`, `occupations`, `descent`, `constrained`, `detected`, `working` as applicable |

<a id="output"></a>
## Output

Version 3, `provenance.program` = `mahoqc-cc`. All [SCF results](mahoqc-scf.md#output) stay, with their side-cars; there are no new files. `results.cc`
is inline. Energies, the residual, gaps, Fock elements and their limits are quantities in `hartree`. Amplitudes, their norms, the diagnostic and `metric_defect` are plain dimensionless numbers. Orbital numbers count from zero.

| Member | Meaning |
| --- | --- |
| `model`, `formulation` | As run |
| `reference_energy` | The Hartree–Fock total energy, equal to `results.energy.total` |
| `ccsd` | `correlation`; `total` with the reference; the parts `singles`, `same_spin`, `opposite_spin`, whose sum is `correlation` |
| `triples` | Null for `ccsd`. `correction` and its parts `connected`, `singles` (from the products of singles and integrals) and `fock` (from the occupied–virtual Fock elements; for RHF and UHF zero up to the convergence of the SCF and rounding, for ROHF a real part of the method); `total` = CCSD total plus `correction` |
| `solver` | `iterations`; `residual` and signed `energy_change` of the last one; `history`, one row for each with `iteration`, `correlation_energy`, `energy_change` (null in row 1), `residual`, `diis_pairs` (pairs used for the amplitudes of this row, 0 for a plain step). If no single or double excitation exists, `iterations` is 0, `history` is empty and the two numbers are null |
| `amplitudes` | `singles_norm`, `doubles_norm`: norms over all unique spin-orbital amplitudes, both spins; `t1_diagnostic` ([below](#t1)); `largest_singles` and `largest_doubles` |
| `amplitudes.largest_singles[]` | At most five, by decreasing magnitude, none that is zero: `spin`, `occupied`, `virtual`, `value` |
| `amplitudes.largest_doubles[]` | The same with pairs: `spins`, `occupied`, `virtual`, `value`; the first of `spins` belongs to the first of `occupied` and of `virtual` |
| `alpha`, `beta` | `frozen` (orbital numbers), `active_occupied`, `active_virtual`; `gap`, lowest virtual minus highest occupied energy before freezing, null without occupied or without virtual orbitals; `freeze_gap`, first active minus last frozen, null if none or all are frozen |
| `reference_checks` | What was measured on the reference, [below](#reference-checks) |
| `semicanonical` | Null except for ROHF: for `alpha` and `beta` the `occupied_energies` (frozen ones included) and `virtual_energies`, inline arrays in hartree, and in hartree `reduction_defect`, the [defect](#reference-checks) of this spin, which must not exceed `reduction_limit` |
| `symmetry` | Null when symmetry is off. `forbidden_singles`, `forbidden_doubles`: norms of the amplitudes that the final point group forbids, zero up to rounding |
| `memory` | `planned_bytes` with `ccsd` and `triples` (null for `ccsd`, zero without a triple excitation), `limit_bytes` |

- *Orbital numbers.* For RHF and UHF those of the columns of `results.orbitals`. For ROHF those of the semicanonical orbitals of the **spin**, in the order of `semicanonical`: occupied, then virtual, each by energy with whole degenerate levels together. They are not the columns of the coefficient file.
- *Largest amplitudes.* Single numbers in the reported orbitals. Signs, and the numbers themselves inside a degenerate level, depend on the orbitals. In the closed-shell form the lists hold alpha singles and alpha–beta doubles only, one for each pair of equal amplitudes: the beta single, and the double with both electrons exchanged, are the same number. In spin orbitals the amplitudes of all spins compete for the five places.

<a id="reference-checks"></a>
`reference_checks` has the following members; the [design](../design/cc.md#reference) defines them and their limits.

| Member | Content |
| --- | --- |
| `spectrum` | In hartree. `defect`: for RHF and UHF how far the whole Fock matrix is from the diagonal matrix of the orbital energies; for ROHF the same for the occupied and the virtual block after the semicanonical step, the largest of both blocks and spins, without the occupied–virtual block, which is `fock_coupling`. `scale`, `resolution` and `gate`: every gap must exceed `gate` |
| `stationarity` | In hartree. `scale`, `limit`, and `blocks`: norms of the Fock blocks that vanish at an SCF solution, `alpha_occupied_virtual` and `beta_occupied_virtual` for RHF and UHF; `alpha_open_virtual`, `beta_closed_open` and `sum_closed_virtual` for ROHF |
| `metric_defect` | Dimensionless, `alpha` and `beta`: `scf` for the SCF orbitals, `semicanonical` after that step (null except for ROHF) |
| `fock_coupling` | `alpha`, `beta`: norm of the occupied–virtual Fock block of each spin in hartree. For RHF and UHF zero up to the convergence of the SCF and rounding; for ROHF it can be large and has no limit |

Top-level `thresholds` adds `cc_residual` and `cc_energy_change` (hartree), `cc_metric` (limit of `metric_defect`) and `cc_forbidden` (limit of both norms in `symmetry`, null when off).

<a id="warnings-errors-and-exit-status"></a>
## Warnings, errors and exit status

Exit status 0 on success, 1 on [error](outputs.md#error-documents), without partial results. The [SCF warnings and errors](mahoqc-scf.md#warnings-errors-and-exit-status) apply. UHF and ROHF add one warning:
`spin_squared is that of the reference determinant; the coupled-cluster wave function is in general not a spin eigenfunction`.

The first failure is reported, in this order:

| Stage and condition | Kind | Location |
| --- | --- | --- |
| [Common envelope](mahoqc-scf.md#validation-order): unknown top-level key, then `schema` | `invalid_input` | the key |
| Scalar type not built, or complex (an unknown name is `invalid_input`) | `unsupported` | `numerics.scalar_type` |
| Unknown name of a threshold, then `output`, then a section that is not an object, `cc` last | `invalid_input` | the key |
| `system`, `method` with the SCF thresholds, `symmetry` (its controls, the detection and the subgroup), `basis`, integrals | as for [`mahoqc-scf`](mahoqc-scf.md#validation-order) | |
| Unknown key, wrong type or value inside `cc`, then a bad value of the two CC thresholds | `invalid_input` | the key |
| `closed_shell` with UHF or ROHF | `invalid_input` | `cc.formulation` |
| Frozen core above the smaller spin population | `invalid_input` | `cc.frozen_core` |
| Start of the SCF: reduction of the overlap matrix, then the contents of `symmetry.occupations` | as for [`mahoqc-scf`](mahoqc-scf.md#validation-order) | |
| Unusable restart; SCF not converged | `invalid_input` or `io_failure`; `not_converged` | `method.guess.file` or `method.guess.record`; null |
| SCF convergence not within the default thresholds, orbitals not orthonormal | `numerical_failure` | null |
| RHF and UHF: gap, then stationarity. ROHF: stationarity, the semicanonical step, then the gap | `numerical_failure` | null |
| Frozen core that splits a degenerate level, or whose cut is not separated | `invalid_input` | `cc.frozen_core` |
| An energy denominator too close to zero | `numerical_failure` | null |
| More memory needed than allowed, for CCSD or for the triples; the message has both numbers of bytes | `invalid_input` | `cc.memory_mib` |
| CCSD not converged; the message has the last energy change and residual | `not_converged` | null |
| Amplitudes that the point group forbids are too large | `numerical_failure` | null |
| Output directory missing or not writable | `io_failure` | `output.directory` |

A number that is not finite is a `numerical_failure` where it arises, a symmetry count beyond the range of integers `unsupported`, both with null location; `internal_error` is a defect of the program or lack of memory. The messages of `numerical_failure`
name the check and, where they apply, the spin, the value and the limit. The memory of the triples is tested before the first CCSD iteration, so that a run does not fail for it after converging.

What to do, by the stage that the message names:

- *`SCF did not converge`* (`not_converged`). Raise `method.max_iterations`, or try another starting guess or a wider scalar type. The keys and thresholds of CC do not help.
- *`CCSD reference: ... metric defect`* (`numerical_failure`): the SCF orbitals are not orthonormal within `cc_metric`. The limit grows with the condition number of a [nearly dependent basis](mahoqc-scf.md#nearly-dependent-bases), where the remedies are.
  Until 2026-12-26 ordinary molecules such as acetylene and benzene in cc-pVDZ were refused with symmetry off, and butadiyne always ([record](../verification/cc.md#reference-metric)); they now run in `binary64`. `the overlap spectrum gives no metric limit in this scalar type`: the same, beyond any test.
- *`semicanonical reduction defect`* (`numerical_failure`, ROHF): this limit does not grow with the condition number, so that an open shell in an extremely dependent basis can be refused here.
  `nonfinite limit of the ... semicanonical reduction defect`: levels near the largest number of the type; use a wider one.
- *Symmetry tests of the SCF*, for example `Retained orthogonality failure` (`numerical_failure`): [the same remedies](mahoqc-scf.md#nearly-dependent-bases).
- *`CCSD did not converge`* (`not_converged`). Look at the two numbers; raise `cc.max_iterations` if they are close to the thresholds or were still falling, loosen the thresholds if the residual stays at the level of rounding ([below](#limits-per-scalar-type)), and suspect the reference if they do not fall.
- *`cc.memory_mib`*: raise the limit, lower `cc.diis_size`, or freeze the core.
- *A small `gap`, or a solution that breaks the symmetry:* choose another reference or subgroup.

The output directory is tested last, after the whole calculation: make it before a long run.

<a id="limits-per-scalar-type"></a>
## Limits per scalar type

| Scalar type | Default residual threshold against what the iteration reached in [tests](../verification/cc.md#binary32-residual) |
| --- | --- |
| `binary32` | **Close to the limit of the arithmetic.** The term in the number $n$ of retained orbitals allows for the rounding that was observed; the measured rounding follows no simple law in $n$. In 37 small systems of up to 140 basis functions the default was at least 1.57 times the largest residual once the iteration had come to rest; ethylene in cc-pVDZ needs 8 iterations. The factor 32 is an experience and no guarantee: with diffuse, nearly dependent functions the residual [can rest above the default](../verification/cc.md#residual-default). If CCSD ends in `not_converged` with a residual near the default that no longer falls, give `cc_residual` a value two to four times the default, that is from $n=14$ on $64\,e\,n$ to $128\,e\,n$, or $7.6\cdot10^{-6}\,n$ to $1.5\cdot10^{-5}\,n$ hartree, or use a wider type. A value below the default only makes `not_converged` more likely. In the tests the correlation energies differed from `binary64` by less than $10^{-5}$ hartree, while the Hartree–Fock energies of `binary32` are off by up to $1.3\cdot10^{-3}$. Use `binary64` for results |
| `binary64`, `binary128`, `mpfr` | At least [700 times](../verification/cc.md#solver-attainable-accuracy) above it; `binary64` is the production type |

The norms in `symmetry` stay below `cc_forbidden` by a factor of 200 in `binary32` and of $10^7$ in `binary64` in all tests. A refusal points to a broken symmetry, to wrong labels or to a strong amplification of rounding. In `binary32` the check is [coarse](../verification/cc.md#forbidden-calibration).

<a id="examples"></a>
## Examples

The [samples](../../samples/M000009/README.md) are inputs without values. The [regression cases](../../regressions/M000009/README.md) have reference results, among them the published CCSD energies of water (in `cc-water-r-triples` and `cc-water-2r-triples` too, whose (T) energies are not published values) and the published CCSD and CCSD(T) energies of CH2 (`cc-ch2-triplet-uhf`, `cc-ch2-triplet-rohf`, `cc-ch2-singlet-rhf`).
RHF and UHF energies were [compared with another program](../verification/cc.md#external-cc-results); ROHF energies were not, since its documentation does not say how it treats such a reference.

<a id="ccsd"></a>
## CCSD and CCSD(T)

<a id="details"></a>
### Details

The exponential of all single and double excitations acts on the Hartree–Fock determinant; the amplitudes solve the projected Schrödinger equation. (T) adds one noniterative correction from the converged amplitudes.

**The energies are not variational.** They may lie **below** the full CI energy of the same basis. For (T) this happens where one determinant does not dominate, for example at stretched bonds: there (T) is unreliable, and nothing in the output warns of it. An energy below full CI is not an error of the run.

**Convergence is a stopping rule and not an accuracy.** The iteration starts from zero amplitudes and stops when the norm of the residual and the last energy change are both below their thresholds. The error of the energy is of first order in the residual,
with a factor that can be large for a nearly singular system; a small energy change alone shows nothing. The equations have several solutions, and nothing here certifies that the one found is the relevant one. Another `cc.diis_size` may take another path.

**Reference.** The SCF is always run again in the working type, and its result is tested before it is used. Its stability is not tested. What is tested is the energy change and the gradient that the SCF reached, not the limits that were requested. For UHF and ROHF no spin projection is made, and **the coupled-cluster wave function is in general not a spin eigenfunction**;
`results.spin_squared` describes the reference determinant only.

**ROHF.** The amplitudes are those of spin orbitals on the ROHF determinant, and the occupied–virtual Fock elements, which are in general not zero, are kept in CCSD and in (T). (T) needs orbital energies: therefore the orbitals of each spin are first made *semicanonical*,
that is, rotated within all occupied and within all virtual orbitals of the spin until the Fock matrix of this spin is diagonal in each. CCSD with all electrons does not depend on this step.

<a id="frozen-core"></a>
**Frozen core.** For ROHF the semicanonical step comes first, over the full spaces; **then** the lowest `cc.frozen_core` orbitals **of each spin** are frozen, by the energies in `semicanonical`. The two cores are therefore in general different orbitals, in ROHF as in UHF.
Programs differ in this order, and the energies with it. MahoQC follows the order reported for ROHF by [Watts, Gauss and Bartlett (1993)](../references/bibliography.md#watts-1993) and applies it to both UHF and ROHF. A frozen-core ROHF energy is not comparable with one of
[`mahoqc-ci`](mahoqc-ci.md), which freezes common closed orbitals of the ROHF solution. Energies with all electrons do not depend on any of this. The virtual orbitals are never frozen.

<a id="t1"></a>
**`t1_diagnostic`** is the norm of the closed-shell singles divided by the square root of the number of correlated electrons. It is given for RHF, in both formulations, and is null for UHF, for ROHF and without correlated electrons. It comes from CCSD, also for `ccsd(t)`.
In the study of [Lee and Taylor (1989)](../references/bibliography.md#lee-taylor-1989), which correlated only valence electrons and asked for high accuracy, values above 0.02 indicated that a single-determinant treatment deserves suspicion; this is an empirical level and not a test, and the program never warns because of it.
`singles_norm` is another number: it is not divided by anything and counts both spins.

**Symmetry.** The orbitals and labels come from the symmetric SCF, with its [final group](symmetry.md) after any automatic descent. It saves no work in the amplitude calculation; it is a check, `results.cc.symmetry`. A solution that breaks the symmetry needs a [smaller group](symmetry.md#subgroup-selection), down to C1; `symmetry.enabled` false also works.

**Limits of the program.** Energies only; [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md) gives gradients and density matrices. No excited states. All electron-repulsion integrals over the basis functions are kept in memory, about $8n^4$ bytes for $n$ functions in binary64. Real scalar types only.

<a id="memory"></a>
**Memory.** `cc.memory_mib` limits the arrays of the amplitude calculation, not the integrals above, the SCF data or the libraries. There is one plan for each size; the limit accepts or refuses it and never changes a number. CCSD and the triples run one after the other, and each alone must fit. In binary64, in MiB, without frozen core,
for $n$ functions and $o$ occupied orbitals of each spin:

| $n$ | $o$ | Closed shell: CCSD | with `diis_size` 0 | triples | Spin orbitals: CCSD | with `diis_size` 0 | triples | Integrals (not counted) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 5 | 1.4 | 0.8 | 0.7 | 3.7 | 2.2 | 1.2 | 2.5 |
| 60 | 8 | 25.7 | 15.0 | 12.9 | 70.0 | 39.8 | 21.2 | 98.9 |
| 100 | 10 | 119.1 | 69.5 | 62.4 | 326.8 | 183.7 | 101.1 | 762.9 |
| 200 | 20 | 1894.6 | 1103.0 | 600.9 | 5251.5 | 2921.3 | 1121.4 | 12207.0 |

Halve the numbers for binary32, double them for binary128, and multiply them by nine for MPFR(256). `memory.planned_bytes` of a run, and the message of a refusal, have the exact numbers. The time of one CCSD iteration grows as $n^4o^2$, that of the triples as $o^3v^4$ and $n^4o^3$ with $v$ virtual orbitals.

<a id="derivation"></a>
### Derivation

Energy and residual with orbitals dressed by the singles [`CC-EQ-003`](../formulation/cc/cc.md#cc-eq-003)–[`CC-EQ-011`](../formulation/cc/cc.md#cc-eq-011); spin blocks [`CC-EQ-012`](../formulation/cc/cc.md#cc-eq-012)–[`CC-EQ-017`](../formulation/cc/cc.md#cc-eq-017); closed shell
[`CC-EQ-018`](../formulation/cc/cc.md#cc-eq-018)–[`CC-EQ-021`](../formulation/cc/cc.md#cc-eq-021); norm and step [`CC-EQ-022`](../formulation/cc/cc.md#cc-eq-022), [`CC-EQ-023`](../formulation/cc/cc.md#cc-eq-023); frozen core and ROHF
[`CC-EQ-025`](../formulation/cc/cc.md#cc-eq-025)–[`CC-EQ-027`](../formulation/cc/cc.md#cc-eq-027); triples [`CC-EQ-028`](../formulation/cc/cc.md#cc-eq-028), [`CC-EQ-029`](../formulation/cc/cc.md#cc-eq-029) and
[`CC-EQ-031`](../formulation/cc/cc.md#cc-eq-031)–[`CC-EQ-034`](../formulation/cc/cc.md#cc-eq-034); diagnostic [`CC-EQ-036`](../formulation/cc/cc.md#cc-eq-036); error of the energy [`CC-EQ-115`](../derivations/cc/cc.md#cc-eq-115).
[Derivation](../derivations/cc/cc.md); [design](../design/cc.md), with the [reference and its checks](../design/cc.md#reference), the [solver](../design/cc.md#solver) and the [memory plan](../design/cc.md#memory).

<a id="basis"></a>
### Basis

[Purvis and Bartlett (1982)](../references/bibliography.md#purvis-bartlett-1982), DOI `10.1063/1.443164` (CCSD);
[Raghavachari et al. (1989)](../references/bibliography.md#raghavachari-1989), DOI `10.1016/S0009-2614(89)87395-6` (the (T) correction);
[Watts, Gauss and Bartlett (1993)](../references/bibliography.md#watts-1993), DOI `10.1063/1.464480` ((T) for ROHF, semicanonical orbitals, order of freezing);
[Rittby and Bartlett (1988)](../references/bibliography.md#rittby-1988), DOI `10.1021/j100322a004` (CCSD on an ROHF determinant);
[Koch et al. (1996)](../references/bibliography.md#koch-1996), DOI `10.1063/1.471227` (dressed integrals);
[Scuseria, Lee and Schaefer (1986)](../references/bibliography.md#scuseria-1986), DOI `10.1016/0009-2614(86)80461-4` (DIIS);
[Lee and Taylor (1989)](../references/bibliography.md#lee-taylor-1989), DOI `10.1002/qua.560360824` (the diagnostic);
[Helgaker, Jørgensen and Olsen (2000)](../references/bibliography.md#helgaker-jorgensen-olsen-mest), DOI `10.1002/9781119019572`.
See the [verification record](../verification/cc.md), with the [published energies](../verification/cc.md#published-values) of water and CH2 that the program reproduces and the tests of the [executable](../verification/cc.md#record-part-f).
