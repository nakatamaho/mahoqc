# `mahoqc-gausslet-scf`

Verified at M10

Solve closed-shell Hartree–Fock for a molecule in a basis of [gausslets](#gausslet-hartree-fock), functions on a grid that is fine at the nuclei, and write the [Hamiltonian](#export-of-the-hamiltonian) and the occupied orbitals to files for later programs.

**Status.** Written in G4 parts B and C of the [gausslet line](../../ROADMAP.md#gausslet-line) by an AI agent (2026-12-30), accepted by the owner the same day, as G4 as a whole. The line above names the last closed milestone of the main line, as on all pages; this page belongs to G4 of the gausslet line, whose last closed milestone is G5; it was last verified in the [exit review of G6](../verification/gausslet-cc.md#exit-review), which is not closed yet.

The settings of the basis have been measured for four systems only: He, H2, Be and LiH. The program has **no defaults** for them and does not tell you how far its energy is from the limit of a complete basis; see [errors](#errors-of-the-energy).

## Usage

Run `mahoqc-gausslet-scf input.json > result.json`, or supply JSON on standard input with `-`. With the installed programs on `PATH`, a coarse helium atom that takes a second:

```bash
mahoqc-gausslet-scf - > result.json <<'JSON'
{
  "schema": {"name":"mahoqc-input", "version":2},
  "system": {"charge":0, "multiplicity":1, "geometry":{"unit":"bohr", "atoms":[
    {"element":"He", "position":[0,0,0]}]}},
  "method": {"name":"rhf"},
  "gausslet": {
    "line":"w652-1", "strength":0.6, "core_factor":1, "spacing":10, "box":{"margin":4}, "on_sites":"both",
    "integral_bits":20, "coulomb_sum":{"tolerance":1e-3, "range":40, "last_node":200},
    "start":[{"atom":0, "exponent":2}, {"atom":0, "exponent":1}]},
  "numerics": {"scalar_type":"binary64"}, "output": {"prefix":"he"}
}
JSON
```

`results.energy.total` is −2.85632552377121 hartree with 1331 functions; the limit of a complete basis is −2.86168. [Samples](../../samples/G000004/README.md): this one, [helium](../../samples/G000004/gausslet-he/README.md) with settings that were measured, and [LiH](../../samples/G000004/gausslet-lih/README.md).

<a id="input"></a>
## Input

The common sections `schema`, `system`, `numerics` and `output` ([rules](input-document.md)), and `method` and `gausslet`. **All lengths in `gausslet` are in bohr, whatever the unit of the geometry is.** *Required* keys have no default.

| Key | Type and default | Values |
| --- | --- | --- |
| `schema.name`, `schema.version` | string, integer, required | `mahoqc-input`, `2` |
| `system.geometry` (`unit`, `atoms` with `element` and `position`, or `file`) | object, required | [Inline atoms or XYZ file](input-document.md#geometry); angstrom unless bohr is given. Put a linear molecule along an axis |
| `system.charge`, `system.multiplicity` | integers, required | A closed shell with at least two electrons, so the multiplicity is 1 |
| `basis`, `symmetry` | – | Refused: this program does not use them |
| `method.name` | string, required | `rhf` |
| `method.max_iterations` | integer, 40 | At least 1; updates of the trial space |
| `gausslet.line` | string, required | `w652-1`, the only line that is built in: filter W652, one stage |
| `gausslet.strength` | real, required | Positive. $\gamma_0$: smaller is finer everywhere near nuclei; the number of functions grows about as $\gamma_0^{-3}$ |
| `gausslet.core_factor` | real, required | Positive. $f_{\rm c}$ in the core size $f_{\rm c}\gamma_0/Z_A$ of nucleus $A$, the length below which the grid gets no finer |
| `gausslet.spacing` | real, required | Positive. Spacing of the grid far from all nuclei |
| `gausslet.box` | object, required | Exactly one of the next two |
| `gausslet.box.margin` | real | Positive. The grid ends this far beyond the outermost nuclei |
| `gausslet.box.sites` | array | First and last site of each axis, `[[-5,5],[-5,5],[-5,5]]`, up to 4096 from site 0; for small tests |
| `gausslet.on_sites` | string, required | Which [centers of the map](#centers-of-the-map) lie on sites. `both`: one or two on each axis, for two the strength is lowered by at most a quarter; refused for more. `first`: only the first center, any number of them |
| `gausslet.integral_bits` | integer, required | 1 to one below the precision of the type. Goal $2^{-b}$ for the relative error of the one-dimensional integrals |
| `gausslet.more_sites`, `gausslet.more_nodes` | integers, 0 | 0 to 4096. Reserves for the integrals; try `more_sites` 6 to 12 if a small set of sites is refused with `Goal missed` |
| `gausslet.coulomb_sum.tolerance` | real, required | At least four unit roundoffs. Limits two relative errors of the [Gaussian sum](#gaussian-sum) for $1/r$, each on its own |
| `gausslet.coulomb_sum.range` | real, required | At least the diagonal of the box that contains all kept sites and all nuclei, rounded outward; so a little more than nuclei and margins need |
| `gausslet.coulomb_sum.last_node` | real, required | Positive, bohr$^{-1}$. The last node $\tau_+$ is the first of the grid that is not below it. Near $1/\tau_+$ the sum has a [larger error](#gaussian-sum) than the tolerance |
| `gausslet.start` | array of objects, required | `gausslet.start.atom` (from 0) and `gausslet.start.exponent` (positive, bohr$^{-1}$): functions $e^{-\zeta r}$ around an atom. As many as occupied orbitals up to `max_vectors`. Functions that depend on others are dropped; as many as occupied orbitals must remain |
| `gausslet.least_shift` | real, 0.125 | Positive, hartree. Smallest shift of the preconditioner. The equations do not depend on it, but the path does, and so can the stationary state that is reached |
| `gausslet.max_vectors` | integer, the larger of 24 and six for each occupied orbital | Three for each occupied orbital up to 65536. Limit of the trial space |
| `gausslet.memory_mib` | integer, 1024 | 1 to 8796093022207. Limit of the [planned bytes](#memory) |
| `gausslet.export` | object, `{}` | The next three |
| `gausslet.export.hamiltonian` | Boolean, true | Write the [Hamiltonian](#export-of-the-hamiltonian). The orbitals are always written |
| `gausslet.export.dense` | Boolean, false | Add $h$ and $\mathcal V$ as complete matrices; not without `hamiltonian` |
| `gausslet.export.dense_mib` | integer, 64 | 1 to 8796093022207. Limit of **one** such matrix; 64 admits 2896 functions in binary64 |
| `numerics.scalar_type` | string, required | `binary32`, `binary64`, `binary128`, `mpfr` as built |
| `numerics.precision_bits`, `numerics.threads` | integers, 256 and 1 | For `mpfr` 256 only, since the line data exist for this precision; [backend threads](input-document.md#numerics) |
| `numerics.thresholds.gausslet_residual` | real, $e^{3/8}$ hartree ($1.3\cdot10^{-6}$ in binary64) | Positive. Norm of the residual at which the solution counts as converged; $e$ is the spacing of the type at one. The smallest value is $16\,m\,e^{3/4}$ for `max_vectors` $m$, $7\cdot10^{-10}$ in binary64 with 24. In binary32 the default needs `max_vectors` 24 or less |
| `output.directory`, `output.prefix`, `output.inline_limit` | string, string, integer | [Common rules](input-document.md#output). A prefix is needed on standard input. `inline_limit` has no effect: which arrays are files is fixed |

The echo `input` has every default filled in. Run it again to get the same results and files.

<a id="centers-of-the-map"></a>
**Centers of the map.** Each axis has its own, made from the coordinates of the nuclei on it. The nuclei are taken by increasing core size, those of equal size in the order of the input. A nucleus that is within a quarter of **its own** core size of a center that exists already gets none of its own; it belongs to the first such center ([`GPB-EQ-003`](../formulation/gausslet/product-basis.md#gpb-eq-003)). `both` and `first` put centers on sites and not every nucleus: one that shares a center with another can be off the sites with `both` too, and a [warning](#warnings-errors-and-exit-status) says so. The integrals always use the true positions.

<a id="gaussian-sum"></a>
**Gaussian sum.** Its relative error has three parts ([`CGS-EQ-002`](../formulation/gausslet/mapped-integrals.md#cgs-eq-002)). `tolerance` limits the first two separately: the error of the step, at every distance, and that of the smallest exponents at the distance `range`. The third is the missing short range: at most $\operatorname{erfc}(r\tau_+)$ for $r\ge1/(\sqrt2\tau_+)$, which is 0.16 at $r=1/\tau_+$, 0.005 at twice and $2\cdot10^{-5}$ at three times this distance. In the example above, with the tolerance $10^{-3}$, the sum is wrong by 4 % at $1/\tau_+$. Below, it stays finite while $1/r$ does not. So `last_node` is a setting of its own, to be varied like the others.

<a id="choice-of-the-model"></a>
**How to choose the model.** The [measured settings](#errors-of-the-energy) are an example and not a recommendation for other systems: `strength` 0.28, `core_factor` 1, `spacing` 10, `margin` 10, `on_sites` `both`, `integral_bits` 40, sum `1e-10`, 75, 40000. For another system compare at least two strengths, 0.35 and 0.28 for example: for the four systems the error fell by a factor near 4 between these. Compare a larger margin and a smaller spacing as well, and other starts, since the solver finds *a* stationary state and not always the lowest one.

<a id="output"></a>
## Output

Version 3, `provenance.program` = `mahoqc-gausslet-scf`; `provenance.data_files` has the line data that are part of the program, with the kind `gausslet_line`. `results` in this order:

| Member | Content |
| --- | --- |
| `energy` | `total`; `nuclear_repulsion`, `one_electron`, `two_electron`; `kinetic`, a part of `one_electron`; `coulomb` and `exchange`, the parts of `two_electron`. Hartree |
| `electron_counts` | `n_alpha`, `n_beta` |
| `orbitals.spatial` | **Occupied orbitals only.** `energies`, hartree; `occupations`; `fock`, $[n_o,n_o]$, the Fock matrix among these orbitals as computed, hartree; `coefficients`, file, $[N,n_o]$. The orbitals are not canonical: `energies` are eigenvalues of the symmetric part of `fock` and belong to a rotation of the columns |
| `solver` | `outcome`, always `converged`; `residual`, hartree; `updates`, one row for each with `vectors`, `restarted`, `accepted`, `energy`, `residual`, `inside` (part of the residual in the trial space), `noise` (estimated rounding of the energy), `occupied` and `empty` (highest occupied and lowest empty level of the trial space), null where not reached; `applications`: how often each operator was applied, `one_body` and `interaction`, and **apart from these** `rounding` with the same two members for the estimate of the rounding. The run above has 13 and 34, and 2 and 2 |
| `error_estimates` | [What the run can estimate](#errors-of-the-energy), hartree: `arrays` with `kinetic`, `attraction`, `metric`, `interaction`, `weights` and their sum `total`; `orthonormality`; `convergence`; `rounding` with `typical`, `energy` and `residual`. Then `not_estimated`, a list of names, and `statement`, a sentence |
| `basis` | `functions`; `axes`: `axis`, `centers` and `cores` in bohr, `strength` in effect, `spacing`, `sites` (`first`, `last`), `nearest_site`, the distance of each nucleus from the nearest site between `first` and `last`, **in sites**; `line`: `name`, `bank`, `stages`, `width` |
| `hamiltonian` | The [export](#export-of-the-hamiltonian), or null |
| `memory` | `planned_bytes`, `limit_bytes` |

`thresholds` has `gausslet_residual`; `small_problem_gradient`, the limit for the equations in the trial space when it is full; `energy_allowance`, the rise of the energy that is accepted apart from its rounding. All in hartree.

<a id="files"></a>
**Files**, always, whatever `inline_limit` says: `<prefix>.gausslet_orbitals.bin` and those of the export, for each set of arrays `<prefix>.gausslet_<array>_<number>.bin` with `overlap`, `kinetic`, `gaussian`, `one_body_records`, `pair` and `pair_records`. The two dense matrices have no number: `<prefix>.gausslet_dense_one_body.bin` and `<prefix>.gausslet_dense_interaction.bin`. For `mpfr` the ending is `.txt`. They get their names one after the other when everything is computed, after all checks. A run that fails before leaves files of an earlier run as they were. After an I/O error during the renaming, files of both runs can stand side by side: use those of a successful output only, which has their checksums.

<a id="warnings-errors-and-exit-status"></a>
## Warnings, errors and exit status

| Warning | When |
| --- | --- |
| `Stability of the RHF solution was not tested` | Always |
| `Nucleus <a> is <d> sites from the nearest site of axis <x>; the shares of the error were not measured for such a basis` | More than $2^{-10}$ sites. The cusp of the density is described less well there. With a box from `sites` the nucleus can lie beyond the first or the last site |
| `Element <X>: the settings were measured for charges up to 4 only` | An element beyond Be |
| `binary32: the typical rounding of the energy is <s> hartree` | In binary32 |
| `An empty level of the trial space lies below an occupied one; try another start` | In the last update. Without this warning a lower solution can exist as well |

Exit 0 on success, 1 on [error](outputs.md#error-documents), without results. An error before the files get their names leaves no new file; one during the renaming can leave some, see [files](#files). All but the last four rows come before any integral, at once; only too few independent starting functions are found after the integrals.

| Condition | Kind | Location |
| --- | --- | --- |
| Unknown, missing or wrong key; `basis` or `symmetry`; both or none of `margin` and `sites` | `invalid_input` | The key |
| `Not a closed shell`; `No electrons` | `invalid_input` | `system.multiplicity`; `system.charge` |
| `The threshold of ... hartree cannot be reached ...` | `invalid_input` | `numerics.thresholds.gausslet_residual` |
| Too few or too many starting functions, or too few independent ones | `invalid_input` | `gausslet.start` |
| `No line ...`; no line data for this precision | `invalid_input`; `unsupported` | `gausslet.line`; `numerics.precision_bits` |
| `More than two centers cannot all be put on sites`; `Alignment lowers the strength below three quarters` | `invalid_input`; `numerical_failure` | `gausslet.on_sites`: use `first` |
| `Range of the Gaussian sum below the diagonal of the box` | `invalid_input` | `gausslet.coulomb_sum.range` |
| `Sum without two regular nodes`: `last_node` too small for `range` and `tolerance`; `Sum outside the range of the type` | `invalid_input`; `numerical_failure` | `gausslet.coulomb_sum` |
| Sites beyond 4096; sizes that are not representable; more occupied orbitals than functions | `unsupported`, the last `invalid_input` | `gausslet.box` |
| `One dense matrix needs ...`; `The calculation needs ... bytes by its plan ...` | `invalid_input` | `gausslet.export.dense_mib`; `gausslet.memory_mib` |
| Output directory; no prefix | `io_failure`; `invalid_input` | `output.directory`; `output.prefix` |
| More than 58 atoms in `binary32`, the [limit of the nuclear repulsion](mahoqc-system.md#limits-per-scalar-type) | `invalid_input` | `system.geometry` |
| `Axis x: Goal missed ...`, a weight that is not safe to divide by, a map or a number outside the range of the type | `numerical_failure` | null |
| `The solution is not converged: ...` with `limit_reached` or `stalled` and the reason, the number of updates, the residual and the last accepted energy. Try another start or more updates | `not_converged` | null |
| A file cannot be written or renamed | `io_failure` | `output.directory` |

<a id="limits"></a>
## Limits

- Closed shells. No open shells, gradients, correlation, symmetry, added Gaussians or virtual orbitals; the second-order energy for its output is that of [`mahoqc-gausslet-mp2`](mahoqc-gausslet-mp2.md). The exported Hamiltonian is no input of this program.
- *Which solution.* The solver starts from spherical functions around atoms and can end in a higher stationary state. `converged` means a small residual.
- *Nuclei.* All charges run; the settings were measured up to 4. At most two [centers](#centers-of-the-map) of an axis can lie on sites.
- <a id="times"></a>*Time and memory*, one thread, on a shared computer (AMD Ryzen Threadripper 3970X), whole runs with the measured settings:

| System | Functions | Time in binary64 | Memory | Files |
| --- | --- | --- | --- | --- |
| He | 50653 | 24 s | 47 MiB | 2.5 MB |
| H2, 1.4 bohr | 71874 | 1 min | 86 MiB | 12 MB |
| Be | 79507 | 35 s | 55 MiB | 4.1 MB |
| LiH, 3.015 bohr | 127756 | 1.7 min | 118 MiB | 18 MB |
| H2 at 45° between $x$ and $z$ | 152592 | 1.1 min | 110 MiB | 14 MB |

  Most of it is the preparation of the integrals. binary128 is slower by a factor near 100: He needs 44 minutes and 87 MiB. In `mpfr` use small tests only.
- <a id="memory"></a>*Planned bytes* are the larger of the needs of the solver and of the export, for arrays only. Program, tables of the integrals and libraries are not contained.

<a id="gausslet-hartree-fock"></a>
## Gausslet Hartree–Fock

### Details

**Basis.** A gausslet is a smooth, orthonormal function that is nearly zero beyond a few neighbors and acts on smooth functions like a point: a *site*. A coordinate map puts the sites close together at the nuclei and apart elsewhere. A function in three dimensions is a product of three, and all products of a box are used. The overlap matrix is the identity.

**Operators.** One-electron integrals are complete, with $1/r$ written as a sum of Gaussians, so that everything is a sum of products of small matrices. The repulsion of two electrons uses the *diagonal rule*: $(\mathbf i\mathbf i\vert\mathbf k\mathbf k)=\mathcal V_{\mathbf i\mathbf k}$ and all other integrals zero. The solver forms no matrix over all functions; only the [export](#export-of-the-hamiltonian) does, on request.

**Solver.** The orbitals are sought in a small trial space that grows by one preconditioned residual for each orbital and update.

<a id="errors-of-the-energy"></a>
**Errors of the energy.** `error_estimates` has what a run can see: `arrays`, the effect of the errors of the integrals; `orthonormality` and `convergence`, an estimate and no bound; `rounding`, whose `typical` value assumes that errors cancel, while `energy` and `residual` do not (for the 50653 functions of helium with the [settings for binary32](#precision-of-helium) the cautious number is 18 hartree, more than the energy, and guarantees nothing; for small bases it is far smaller; null means that no estimate holds). All belong to the run that prints them.
**The larger errors are not among them.** `not_estimated` names them: `basis_and_box`, `diagonal_rule`, `coulomb_sum`, and `other_solutions`. For the settings [above](#choice-of-the-model) in binary64 [G3](../verification/gausslet-rhf.md#e-shares) assigned three shares to the first three of them, *for these four systems only*, in $10^{-3}$ hartree:

| | He | H2, 1.4 bohr | Be | LiH, 3.015 bohr |
| --- | --- | --- | --- | --- |
| Basis and box | 0.047 | 0.020 | 0.254 | 0.116 |
| Diagonal rule | $2\cdot10^{-5}$ | $8\cdot10^{-6}$ | $4\cdot10^{-5}$ | $4\cdot10^{-5}$ |
| All other settings | $5\cdot10^{-4}$ | $3\cdot10^{-4}$ | 0.004 | 0.004 |

- *Basis and box* is a proxy: the energy compared with an independent reference, with changes of margin and spacing and estimated uncertainties added.
- *Diagonal rule* compares the energy with and without the rule for the same orbitals and adds estimates of the relaxation and of rounding.
- *All other settings* adds changes of the energy with finer sums, integrals and preparation, and estimates of the convergence.

These numbers are no bounds. **They have no share for `other_solutions`**: the solver was started from a few guesses, and nothing excludes a lower solution. Nothing follows from them for heavier atoms, other distances or nuclei off the sites. The number for the diagonal rule belongs to occupied orbitals of Hartree–Fock and says nothing about correlated ones; the second-order energy has [errors of its own](mahoqc-gausslet-mp2.md#measured-errors), and so has [coupled cluster](mahoqc-gausslet-cc.md#measured-errors).

<a id="precision-of-helium"></a>
**Precision.** `binary32` does not admit the [settings above](#choice-of-the-model): 40 bits, the tolerance `1e-10` and a threshold like $10^{-6}$ are refused at their keys. For the same basis of helium it runs with `integral_bits` 20, sum `1e-6`, 75, 40000 (54 terms instead of 95) and its default threshold, $2.5\cdot10^{-3}$ hartree: −2.8615763 hartree, with a `typical` rounding of $1.7\cdot10^{-4}$.
With this basis, goal and sum in three types, and the thresholds $10^{-9}$ in binary64 and $10^{-10}$ in binary128, the energy differs from that in the next wider type by $6\cdot10^{-5}$ hartree in binary32 and $2\cdot10^{-13}$ in binary64 ([record](../verification/gausslet-executable.md#part-c-record)). `mpfr` was not run at this size. `typical` is the size of the rounding and no bound: in one run for LiH the error of the arithmetic was 0.97 of it.

**Nuclei off the sites, molecules off the axes.** Single calculations with the settings above; the energy lies above the reference by, in $10^{-3}$ hartree:

| | `both` | `first` | Distance of the second nucleus with `first` |
| --- | --- | --- | --- |
| H2 at 45° between $x$ and $z$ | 0.012 | 0.020 | 0.21 sites on $x$ and $z$ |
| LiH along $z$ | 0.109 | 0.115 | 0.16 sites on $z$ |

H2 along $z$ with `both` has 0.017, with half as many functions as at 45°. These are no shares of the error, and other distances from the sites can be worse.

### Derivation

- Grid: map [`GCM-EQ-001`](../formulation/gausslet/mapped-integrals.md#gcm-eq-001), two nuclei on sites [`GCM-EQ-003`](../formulation/gausslet/mapped-integrals.md#gcm-eq-003), kept sites [`GCM-EQ-004`](../formulation/gausslet/mapped-integrals.md#gcm-eq-004); Gaussian sum [`CGS-EQ-001`](../formulation/gausslet/mapped-integrals.md#cgs-eq-001).
- Operators: [`GPB-EQ-004`](../formulation/gausslet/product-basis.md#gpb-eq-004) and [`GPB-EQ-006`](../formulation/gausslet/product-basis.md#gpb-eq-006); diagonal rule [`GIN-EQ-005`](../formulation/gausslet/mapped-integrals.md#gin-eq-005).
- Energy [`GRH-EQ-002`](../formulation/gausslet/gausslet-rhf.md#grh-eq-002), Fock operator [`GRH-EQ-004`](../formulation/gausslet/gausslet-rhf.md#grh-eq-004), residual [`GRH-EQ-005`](../formulation/gausslet/gausslet-rhf.md#grh-eq-005), new directions [`GRH-EQ-007`](../formulation/gausslet/gausslet-rhf.md#grh-eq-007), starts [`GRH-EQ-008`](../formulation/gausslet/gausslet-rhf.md#grh-eq-008), convergence [`GRH-EQ-009`](../formulation/gausslet/gausslet-rhf.md#grh-eq-009); effect of the errors of the integrals [`GRH-EQ-107`](../derivations/gausslet/gausslet-rhf.md#grh-eq-107).
- Design: [program](../design/gausslet-executable.md), [solver](../design/gausslet-rhf.md), [basis and operators](../design/gausslet-product.md).

### Basis

Gausslets and the diagonal rule: [White (2017)](../references/bibliography.md#white-2017), DOI 10.1063/1.5007066. The filter W652 was computed by MahoQC from the conditions of [Evenbly and White (2018)](../references/bibliography.md#evenbly-white-2018), DOI 10.1103/PhysRevA.97.052314. Products of mapped gausslets: [White and Stoudenmire (2019)](../references/bibliography.md#white-stoudenmire-2019), DOI 10.1103/PhysRevB.99.081110. Map: [Qiu and White (2021)](../references/bibliography.md#qiu-white-2021), DOI 10.1063/5.0068887. Gaussian sum: [White and Lindsey (2023)](../references/bibliography.md#white-lindsey-2023), DOI 10.1063/5.0180092.
Verification: [shares of the error](../verification/gausslet-rhf.md#e-shares) with references by two routes, [program](../verification/gausslet-executable.md#part-b-record), [precision and full systems](../verification/gausslet-executable.md#part-c-record).

<a id="export-of-the-hamiltonian"></a>
## Export of the Hamiltonian

### Details

`results.hamiltonian` and its files hold everything that is needed to apply the operators, without gausslets or a map. The [format](../design/gausslet-executable.md#format) has the name `mahoqc-gausslet-hamiltonian` and a version of its own, 1.

This index has names and units; what each number means and the order of the matrices in a file stand in the [format](../design/gausslet-executable.md#format) and its [details](../design/gausslet-executable.md#implementation-a). `n` is the number of sites of an axis, `K` that of the Gaussians. *(file)* is an array in a [file](#files).

| Member | Content | Unit |
| --- | --- | --- |
| `format` | `name`, `version` | – |
| `system` | `charges`, `charge`, `electrons` (`total`, `alpha`, `beta`); `positions`; `nuclear_repulsion` | none; `bohr`; `hartree` |
| `line` | The function on the line: `bank`, `stages`, `width`, `spacing`, `first`, `amplitudes`, their errors, `metric`, `fine`, `budgets`, `domain` | none |
| `axes[]` | `sites` (`first`, `last`); `set`, the number of its arrays; `nuclei`, those of each projection; `projections`, their coordinates; `map` with `centers`, `cores`, `spacing` and the plain `strength.value`, `offset` | lengths `bohr` |
| `sets[]`, one for each distinct axis | `positions` and `radii` (uncertainty) of the sites; `weights` | `bohr`; `square_root_bohr` |
| | *(file)* `overlap` and `kinetic`, `[n,n]`; `gaussian`, `[n,n,K,projections]` | `dimensionless`, `hartree`; `dimensionless` |
| | `weight_record`, the errors of the weights; its `largest` and `scale` have a unit | `square_root_bohr` |
| | `records`, those of the matrices, below | |
| `metric` | A sentence: the overlap is the identity | – |
| `sum` | `exponents`; `weights` $\omega_q$; `request`; `first`, `last`, `step`, `node`; the errors `alias`, `merged`, `rounding`, `evaluation` | `reciprocal_bohr_squared`; `reciprocal_bohr` |
| `one_body` | `groups` of nuclei with equal projections, `charged_axis` | none |
| `interaction` | `status`, here always `present`; `reason`, here empty; `operator` | – |
| `interaction.operator` | `rule`, a sentence; `pairs[]`, one for each set, with *(file)* `factors` $P$, `[n,n,K]`, **not** divided by the weights, and `records` | `bohr` |
| `...records` | *(file)* `numbers`, `[fields,matrices]`: one column for each matrix, the rows named by `fields`. Lists with one entry for each matrix: `nodes`, `halo`, `window`, `halved`, for pairs also `uniform`, `local`, `compared`, `unresolved`, `row`, `column` | [`mixed`](outputs.md#units) |
| `conventions` | `order`, `two_electron`, `energy`, `length`; `array_type`, `record_type` and their precisions in bits | – |
| `errors` | For the reader's own orbitals: `one_body` (`kinetic`, `attraction`, `metric`), `sum`, `interaction` (`weights`, `norms`, `norm_errors`) | in the document |
| `dense` | An object in every export. `one_body` and `interaction` are null, or with `export.dense` objects whose member `values` is *(file)* $h$ or $\mathcal V$, `[N,N]` | `hartree` |

Without `export.hamiltonian` the whole `results.hamiltonian` is null.

Function $\mathbf i$ has the position $i_x+n_x(i_y+n_yi_z)$ in every vector. The nuclear repulsion is not part of $h$. **Mind the one-body term:** the rule belongs to $\frac12\sum\mathcal V_{\mathbf i\mathbf k}a^\dagger_{\mathbf i\sigma}a^\dagger_{\mathbf k\sigma'}a_{\mathbf k\sigma'}a_{\mathbf i\sigma}$. Written with the charges $n_{\mathbf i}$ of the sites this is $\frac12 n\cdot\mathcal Vn$ **minus** $\frac12\sum_{\mathbf i}\mathcal V_{\mathbf i\mathbf i}n_{\mathbf i}$.

<a id="reading-the-files"></a>
**Reading.** After the run above this program, Python without packages, applies $\mathcal V$ to the density and forms the Coulomb energy:

```python
import hashlib
import json
from array import array

results = json.load(open("result.json"))["results"]
h = results["hamiltonian"]
assert h["format"] == {"name": "mahoqc-gausslet-hamiltonian", "version": 1}


def numbers(description):
    data = open(description["file"], "rb").read()
    assert hashlib.sha256(data).hexdigest() == description["sha256"]
    return array("d", data)  # binary64 on a little-endian computer


sets = [axis["set"] for axis in h["axes"]]  # of the arrays of x, y and z
nx, ny, nz = (len(h["sets"][s]["weights"]["values"]) for s in sets)
wx, wy, wz = (h["sets"][s]["weights"]["values"] for s in sets)
weight = [a * b * c for c in wz for b in wy for a in wx]
factors = [numbers(pair["factors"]) for pair in h["interaction"]["operator"]["pairs"]]


def along(matrix, n, q, stride, v):
    """The matrix of term q on the axis whose neighbors are `stride` apart."""
    p = matrix[q * n * n:(q + 1) * n * n]
    out = []
    for k in range(len(v)):
        i = k // stride % n
        first = k - i * stride
        out.append(sum(p[i + n * j] * v[first + j * stride] for j in range(n)))
    return out


orbitals = numbers(results["orbitals"]["spatial"]["coefficients"])
size = nx * ny * nz
density = [sum(2 * orbitals[k] ** 2 for k in range(i, len(orbitals), size)) for i in range(size)]
potential = [0.0] * size
for q, omega in enumerate(h["sum"]["weights"]["values"]):
    v = [d / w for d, w in zip(density, weight)]
    for s, n, stride in zip(sets, (nx, ny, nz), (1, nx, nx * ny)):
        v = along(factors[s], n, q, stride, v)
    potential = [p + omega * x / w for p, x, w in zip(potential, v, weight)]
print("electrons", round(sum(density), 12))
print("Coulomb  ", round(sum(d * p for d, p in zip(density, potential)) / 2, 12))
print("printed  ", round(results["energy"]["coulomb"]["value"], 12))
```

It prints 2.0 and twice 2.052192132225. For `binary128` a reader of that encoding is needed, for `mpfr` the files are text. The error records of a run in `binary32` are in `binary64`; `element_type` says so for every file.

**Checks.** A program of MahoQC that reads an export tests version, types, checksums and the relations between the numbers. Archive the output document with a checksum of your own: it contains those of the files, but not its own.

**Sizes** with the measured settings: 2.1 MB for He, 16 MB for LiH, about ten times as much as text in `mpfr`. A dense matrix would have 21 and 131 GB there; use `dense` for a few hundred functions.

### Derivation

[`GPB-EQ-001`](../formulation/gausslet/product-basis.md#gpb-eq-001) (order), [`GPB-EQ-004`](../formulation/gausslet/product-basis.md#gpb-eq-004) ($h$ from the files), [`GPB-EQ-006`](../formulation/gausslet/product-basis.md#gpb-eq-006) ($\mathcal V$), [`GRH-EQ-003`](../formulation/gausslet/gausslet-rhf.md#grh-eq-003) (one-body term). [Design](../design/gausslet-executable.md#format).

### Basis

Two-index interaction and its one-body term: [White (2026)](../references/bibliography.md#white-2026), DOI 10.1063/5.0360287. The format is one of this project. [Verification](../verification/gausslet-executable.md#part-a-record) with a second reader, which has no code of MahoQC and exact arithmetic.
