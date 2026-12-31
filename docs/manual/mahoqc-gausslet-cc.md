# `mahoqc-gausslet-cc`

Verified at M10

Compute the closed-shell CCSD energy in the basis of [gausslets](mahoqc-gausslet-scf.md#gausslet-hartree-fock): CCSD of an [active space](mahoqc-gausslet-mp2.md#active-space) from a run of `mahoqc-gausslet-mp2`, and what all other functions of the basis add, from the residual of the same equations. On request with the (T) correction **of the active space**.

**Status.** Written in G6 part B of the [gausslet line](../../ROADMAP.md#gausslet-line) by an AI agent (2026-12-31), reviewed once by another one, corrected and accepted by the owner the same day. The measured errors were added in part C the same day. The line above names the last closed milestone of the main line, as on all pages; the last closed milestone of the gausslet line is G6, to which this page belongs; it was last verified in its [exit review](../verification/gausslet-cc.md#exit-review).

<a id="errors"></a>
**The errors of these energies are [measured for four systems only](#measured-errors)**, He, H2, Be and LiH, each with one set of [settings](#measured-settings); for Be and LiH the distance from the limit of a complete basis is only estimated. For any other system, distance or setting nothing here says how far an energy is from CCSD of the whole basis or from that limit. The program prints a random error and an estimate of one more share, and [names](#output) the errors that it does not know.

## Usage

Three runs: the determinant, its second-order energy with an active space **and its integrals**, then coupled cluster. With the installed programs on `PATH`, coarse helium, four seconds in all:

```bash
mahoqc-gausslet-scf - > reference.json <<'JSON'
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
mahoqc-gausslet-mp2 - > space.json <<'JSON'
{
  "schema": {"name":"mahoqc-input", "version":2},
  "system": {"charge":0, "multiplicity":1, "geometry":{"unit":"bohr", "atoms":[
    {"element":"He", "position":[0,0,0]}]}},
  "gausslet_mp2": {
    "reference":"reference.json",
    "functions":[
      {"atom":0, "angular_momentum":0, "exponents":[0.25, 0.7, 2, 6, 18]},
      {"atom":0, "angular_momentum":1, "exponents":[0.4, 1.1, 3, 9]},
      {"atom":0, "angular_momentum":2, "exponents":[0.8, 2.2, 6]},
      {"atom":0, "angular_momentum":3, "exponents":[1.3, 3.6]}],
    "active":{"orbitals":30, "integrals":true}},
  "numerics": {"scalar_type":"binary64"}, "output": {"prefix":"space"}
}
JSON
mahoqc-gausslet-cc - > cc.json <<'JSON'
{
  "schema": {"name":"mahoqc-input", "version":2},
  "system": {"charge":0, "multiplicity":1, "geometry":{"unit":"bohr", "atoms":[
    {"element":"He", "position":[0,0,0]}]}},
  "gausslet_cc": {"space":"space.json"},
  "numerics": {"scalar_type":"binary64"}
}
JSON
```

`results.energy.correlation` is −0.041628 hartree with an estimated standard deviation of 0.000009: −0.040770 from CCSD with 29 active orbitals, −0.000857 for the doubles outside and −0.0000007 for the singles outside. (30 orbitals were asked for; a set of equal occupations is not divided.) The basis is coarse, and the energy is no result for helium.

[Samples](../../samples/G000006/README.md): this [helium](../../samples/G000006/gausslet-he-cc/README.md), and [LiH](../../samples/G000006/gausslet-lih-cc/README.md) with triples.

<a id="input"></a>
## Input

The common sections `schema`, `system`, `numerics` and `output` ([rules](input-document.md)) and `gausslet_cc`. *Required* keys have no default.

| Key | Type and default | Values |
| --- | --- | --- |
| `schema.name`, `schema.version` | string, integer, required | `mahoqc-input`, `2` |
| `system.geometry` (`unit`, `atoms` with `element` and `position`, or `file`) | object, required | The molecule **of the reference**: the same nuclei in the same order at the same positions, equal in every bit in bohr. Copy the section from the first input |
| `system.charge`, `system.multiplicity` | integers, required | Those of the reference; a closed shell |
| `method`, `basis`, `symmetry`, `gausslet`, `gausslet_mp2` | – | Refused: determinant, basis and active space are those of the runs before |
| `gausslet_cc.space` | string, required | Path of the output document of `mahoqc-gausslet-mp2`, absolute or relative to the directory of the input. That run needs `active` with `integrals` `true` and no frozen core, and the same scalar type. Its files must stand **beside it**, and it must [find its reference](#files-of-the-runs-before) |
| `gausslet_cc.model` | string, `ccsd` | `ccsd` or `ccsd(t)`. The second one adds the [triples](#triples) of the active space |
| `gausslet_cc.random_vectors` | integer, 16 | 8 to 16777216 vectors for the [ratio](#outside); 0 leaves everything outside of the active space out |
| `gausslet_cc.seed` | integer, 1 | 0 to 9223372036854775807. Equal seeds give equal random vectors in every scalar type; none is a vector of `mahoqc-gausslet-mp2` |
| `gausslet_cc.max_iterations` | integer, 100; 300 for `mpfr` | At least 2: evaluations of the CCSD residual |
| `gausslet_cc.diis_size` | integer, 8 | 0 to 8 vectors for the extrapolation; 0 and 1 switch it off |
| `gausslet_cc.memory_mib` | integer, 16384 | 1 to 8796093022207. Limit of the [planned bytes](#memory) |
| `numerics.scalar_type` | string, required | `binary32`, `binary64`, `binary128`, `mpfr` as built; that of the runs before |
| `numerics.precision_bits`, `numerics.threads` | integers, 256 and 1 | For `mpfr` 256 only, as for the reference; [backend threads](input-document.md#numerics) |
| `numerics.thresholds` | object, `{}` | Empty: this program has no input threshold |
| `output.directory`, `output.prefix`, `output.inline_limit` | string, string, integer | [Common rules](input-document.md#output). The program writes no file; the directory must exist all the same |

The echo `input` has every default filled in. Run it again with the same files to get the same results.

<a id="files-of-the-runs-before"></a>
**Files of the runs before.** The program reads two documents with their files. The second one, of `mahoqc-gausslet-scf`, is found from the key `gausslet_mp2.reference` in the first one, relative to the directory of **the first document**. So keep the document of `mahoqc-gausslet-mp2` where its input was, or give an absolute path there. The SHA-256 that the first document has for its reference decides whether the file is the right one. A document contains the times of its run; so if you run `mahoqc-gausslet-scf` again, run `mahoqc-gausslet-mp2` again too.

<a id="choice-of-the-active-space"></a>
**How to choose the active space.** It is made by `mahoqc-gausslet-mp2` with `active.orbitals`, from the natural orbitals with the largest occupations.

- *More orbitals* leave less for the correction outside, so that the random error and `left` usually fall; neither must, and the noise of the second-order energy stays. In trials of the development, which are no measurement, the correction had a useful size from about 60 orbitals on.
- *What it costs:* the integrals, $m^4$ numbers for $m$ occupied and active orbitals while CCSD runs: 0.9 GB in `binary64` for 100 active orbitals, 4.3 GB for 150, 13 GB for 200. Integrals and memory limit the space, not CCSD itself.
- *The first space* (`functions` and `space` of `mahoqc-gausslet-mp2`) should be clearly richer than the active one, which is cut from it; it need not be larger, and `active.orbitals` above its size keeps all of it. It decides how good the second-order energy is that is scaled here. Read `step.left.magnitude` and the warning there first.
- Leave `random_vectors` there at its default or higher: its standard deviation enters here, times the ratio. With 0 there, nothing outside is computed here, unless that first space was the whole empty space.

<a id="measured-settings"></a>
**Settings that were measured**, for these four only: `mahoqc-gausslet-scf` and `mahoqc-gausslet-mp2` with their [measured settings](mahoqc-gausslet-mp2.md#measured-settings), `strength` 0.28 among them, and on top of them `gausslet_mp2.active.integrals` `true` and those of the table; `seed` 1, everything else at its default. The runs had `gausslet_mp2.memory_mib` set to 8192; the default is enough for them. They are the ones to use for these systems, and a starting point and no recommendation for others.

| System | `gausslet_mp2.active.orbitals` | `gausslet_cc.random_vectors` | `gausslet_cc.model` |
| --- | --- | --- | --- |
| He | 100 | 16 | `ccsd` |
| H2, 1.4 bohr | 100 | 32 | `ccsd` |
| Be | 150 | 16 | `ccsd(t)` |
| LiH, 3.015 bohr | 100 | 16 | `ccsd(t)` |

With 200 active orbitals only the [triples](#triples) of Be and LiH were measured, at `strength` 0.5 and without random vectors. The limits `memory_mib` were *set* to 24576 here and 6144 in `mahoqc-gausslet-mp2`; the planned bytes, 14886 and 1775 MiB at most, are below the defaults.

<a id="output"></a>
## Output

Version 3, `provenance.program` = `mahoqc-gausslet-cc`. `provenance.data_files` has, in the order in which they are read, the document of the active space (kind `gausslet_space`), its four files (`gausslet_space_file`), the document of the determinant (`gausslet_reference`) and its files (`gausslet_reference_file`), with the SHA-256 of what was read. An error document lists those that were accepted before the error. `results` in this order:

| Member | Content |
| --- | --- |
| `energy` | `reference`, the total Hartree–Fock energy; `active_space`, the CCSD correlation energy of the active space; `outside` and `singles_outside`, what the doubles and the singles of all other functions add, or null; `correlation`, their sum; `total`, reference and correlation, **without triples**; hartree. `kind`: `whole_basis`; `active_space`, nothing outside was computed; `whole_active`, the active space has all empty orbitals, and both parts outside are 0. `reason`: why nothing outside was computed, or null. `outside_resolved`: false if the part outside is lost in the noise ([warning](#warnings-errors-and-exit-status)); null if it was not computed |
| `standard_deviation` | Of `correlation`, hartree, an [estimate](#outside); null without random vectors |
| `left` | 6 % of the magnitude of what was added, hartree: an [estimate](#outside) of what the correction leaves, no bound; null if nothing was added |
| `ratio` | `value` $\hat f$ and `standard_deviation`, pure numbers; `length`, `length_second_order` of the two steps; `lowering`, `lowering_second_order`, their mean lowerings, hartree; `random_vectors`; `length_vectors`, always 8; `seed`; `residual_in_space` with `largest` and `limit` of a test of the arithmetic, hartree. Or null |
| `second_order` | Second-order energies, hartree: `whole_basis` with its `standard_deviation` and `left`, the magnitude of what its step leaves, from the run before (null if not there; both 0 if that run had the whole empty space); `active_space`, formed again here |
| `active_space` | `functions` of the basis, `occupied` and `active` orbitals; `singles`, `same_spin`, `opposite_spin`: the parts of `energy.active_space`, hartree |
| `singles` | For the singles outside: `error_estimate` of their energy, hartree, from the residual that is left and the count of the roundings, no bound; `orbitals`, one entry for each occupied orbital with `iterations`, and `residual` and `residual_limit` relative to the right-hand side. Or null |
| `triples` | Null for `ccsd`. `correction`, its parts `connected`, `singles`, `fock`; `total`, `energy.total` with the correction, hartree; `statement` |
| `solver` | CCSD of the active space: `iterations`, `residual`, `energy_change`, and `history` with `iteration`, `correlation_energy`, `energy_change`, `residual`, `diis_pairs`. Hartree |
| `t1_diagnostic` | From the singles of the active space, [as in `mahoqc-cc`](mahoqc-cc.md#t1). No limit |
| `not_estimated` | Names of errors that **no number of the output shows**: `basis_and_box`, `diagonal_rule`, `coulomb_sum`, `other_solutions`; `virtual_space` if nothing outside was computed (`kind` = `active_space`); `second_order_step` if a part outside was computed and the run before did not estimate what its step leaves; `triples_outside` with triples of more than two electrons, unless the active space has all empty orbitals |
| `statement` | Sentences on the meaning of the energy |
| `memory` | `planned_bytes`, `limit_bytes` |

`thresholds` has `reference_residual` and `level_gap` as in [`mahoqc-gausslet-mp2`](mahoqc-gausslet-mp2.md#output), and `cc_residual` and `cc_energy_change`, the ends of the CCSD iteration, which are the defaults of [`mahoqc-cc`](mahoqc-cc.md#input). All in hartree. There are no side-car files.

<a id="warnings-errors-and-exit-status"></a>
## Warnings, errors and exit status

Two warnings, both only with a part outside:

- `The correction for the functions outside leaves about <x> hartree by its estimate, above 2e-04; the active space is too small`.
- `The second-order energy outside of the active space, <x> hartree, is not below zero by three of its standard deviations; the part outside is not resolved`. Take more `gausslet_mp2.random_vectors`, or fewer active orbitals.

Warnings of the runs before stand in their own documents; read them too.

Exit 0 on success, 1 on [error](outputs.md#error-documents), without results. The first rows, up to the output directory, come before any calculation with the operators. In errors of a document the text begins with the name of its file and the place in it.

| Condition | Kind | Location |
| --- | --- | --- |
| Unknown, missing or wrong key, a frozen core among them; `method`, `basis`, `symmetry`, `gausslet` or `gausslet_mp2` | `invalid_input` | The key |
| `Not a closed shell`; `No electrons` | `invalid_input` | `system.multiplicity`; `system.charge` |
| The document is no successful output of `mahoqc-gausslet-mp2`, of another scalar type, without active space or integrals, with another `order` of them, or with a frozen core; a file of it has another size or checksum | `invalid_input` | `gausslet_cc.space` |
| `Not the reference of the run that made the active space: its SHA-256 is another one`; a file of the reference has another size or checksum | `invalid_input` | `gausslet_cc.space` |
| A document or a file of it cannot be read | `io_failure` | `gausslet_cc.space` |
| `The nuclei or their positions in bohr are not those of the reference`; another charge | `invalid_input` | `system.geometry`; `system.charge` |
| `The calculation needs ... bytes by its plan ...` | `invalid_input` | `gausslet_cc.memory_mib` |
| Output directory | `io_failure` | `output.directory` |
| `Orbitals, operators and record of the reference do not belong together: ...`; `Rotation of the occupied orbitals is not orthogonal`; `Fock matrix of the occupied orbitals is not diagonal in the given rotation`; `Given occupied orbitals are not in the order of their levels`; `Virtual functions are not orthonormal`; `Active orbitals are not in the order of their levels`; `Integrals do not belong to the active orbitals`; `The second-order energy of the active space is not the recorded one`: the numbers of the files do not fit to each other | `numerical_failure` | `gausslet_cc.space` |
| `CCSD did not converge after ... evaluations: ...` | `not_converged` | null |
| `Lowering of the second-order energy is lost in its scatter`: the mean lowering that divides the ratio is below five of its own standard deviations, so there are too few `random_vectors` here. The warning above is another test, of the energy of the run before with three of its deviations. The error comes when nearly nothing is outside, or in small bases | `numerical_failure` | null |
| `Energy of the singles outside has no minimum: ...`, `Pair energy falls without limit along the step: ...`: the whole basis has an empty level below an occupied one | `numerical_failure` | null |
| `Singles outside do not converge`: 500 iterations, a fixed number; `max_iterations` is for CCSD only | `numerical_failure` | null |
| `Residual of the singles outside is not that of the iteration`: formed anew it is above `residual_limit`; `Energy of the singles outside is not accurate`: the residual leaves more than $10^{-6}$ hartree | `numerical_failure` | null |
| `Length of the step for the ratio is not positive and finite`; `Ratio of the two steps is not positive` | `numerical_failure` | null |
| A residual inside the active space, a number that is not finite | `numerical_failure` | null |

<a id="limits"></a>
## Limits

- Closed shells, all electrons correlated, energies only. No open shells, frozen core, gradients or densities.
- **Triples only in the active space.** What the functions outside would add to them is neither computed nor estimated.
- *The reference* is taken as it is, as in [`mahoqc-gausslet-mp2`](mahoqc-gausslet-mp2.md#limits). The integrals are tested by $h$ and up to 48 single ones, not all.
- <a id="times"></a>*Time.* The vectors of the ratio take most of it, 8 for the lengths and `random_vectors` more, on one thread. One vector needs about $(n_\tau+1)(2n+M)+2n^3$ applications of the interaction, with $n$ occupied and $M$ active orbitals and 7 to 11 terms $n_\tau$. The integrals of the active space take their time in `mahoqc-gausslet-mp2`. The samples take seconds. Whole runs with the [measured settings](#measured-settings), one thread each, beside other work on a shared computer (AMD Ryzen Threadripper 3970X), time and memory of the process, without the run of the determinant:

| System | Active orbitals | `mahoqc-gausslet-mp2` | `mahoqc-gausslet-cc` |
| --- | --- | --- | --- |
| He | 100 | 7 min, 390 MiB | 19 min, 998 MiB |
| H2 | 100 | 11 min, 558 MiB | 42 min, 1053 MiB |
| Be | 150 | 36 min, 1119 MiB | 55 min, 4807 MiB |
| LiH | 100 | 40 min, 1147 MiB | 59 min, 1207 MiB |
| Be at `strength` 0.5, no random vectors | 200 | 6 min, 1727 MiB | 7 min, 14393 MiB |
| LiH at `strength` 0.5, no random vectors | 200 | 9 min, 1784 MiB | 9 min, 14401 MiB |

- <a id="memory"></a>*Planned bytes* count the arrays at the moment with the most of them, before anything is applied: either integrals and CCSD, or the vectors for the part outside, whichever is more. *Not contained:* reading the documents, the program and the libraries. CCSD(T) for four electrons with 200 active orbitals and no random vectors is planned with 14886 MiB, below the default; a larger space, or more electrons, can need a higher limit.

<a id="gausslet-cc"></a>
## Coupled cluster with gausslets

### Details

**The active space.** CCSD is solved as in [`mahoqc-cc`](mahoqc-cc.md#ccsd), by the same module, with the occupied and active orbitals as its basis functions. The determinant stays that of `mahoqc-gausslet-scf`.

<a id="outside"></a>
**The part outside.** The amplitudes are zero for every function outside of the active space, but the CCSD equations are not fulfilled there. The program forms their residual for the whole basis, without a list of virtual orbitals. How much energy the missing doubles bring follows to second order in this residual. For that the second-order energy of `mahoqc-gausslet-mp2` is used: its remainder outside of the active space is multiplied by a **ratio**, the lowering by one step for the CCSD residual over that for the residual of the second-order energy. Both come from the same vectors of random signs, so that much of the scatter cancels. The ratio is computed for each system and fitted to nothing. The singles outside follow from a linear equation without random vectors.

**The energy is therefore a random number,** and no upper value. `standard_deviation` contains the scatter of the ratio and that of the second-order energy. It is a first-order estimate and no bound; results of other seeds often differ by more than one deviation. The part of the ratio is taken from the scatter of the `random_vectors` pairs of lowerings, 16 by default, for **given** lengths of the steps; these come from 8 other vectors, and that they vary too is not contained. So a multiple of it is no guarantee of any confidence, and more `random_vectors` make neither the lengths nor the second-order energy of the run before more accurate. Choose the seed before the run and not by the result. A quotient of means is also slightly biased, by less the more vectors there are.

**What the correction leaves.** `left` is 6 % of what was added. This number was fixed from trials of the development and not changed afterwards. For He, H2, Be and LiH at `strength` 0.5, and He at 0.35, the method without random numbers was compared with CCSD of the whole basis: it left 1.9 to 3.4 % of what it adds, and **the energy was too low each time**. So `left` is an estimate and no bound, it is not subtracted, and more vectors do not make it smaller. It does not contain what the step of the second-order energy leaves: that is `second_order.left`, which enters times the ratio.

**If nothing outside is computed.** With `random_vectors` 0, here or in the run before, the energy is that of the active space alone, without a random number, and `kind` says so. If the run before had the whole empty space of a small basis as its first space, its energy is exact for the basis and enters without a deviation. If the active space itself is the whole empty space, nothing is outside.

<a id="triples"></a>
**Triples.** `ccsd(t)` adds the (T) correction with the orbitals of the active space, as in [`mahoqc-cc`](mahoqc-cc.md#ccsd). It is zero for two electrons. In the measured series its magnitude grew with the active space; that is no law, and nothing tells how much is missing. Measured at `strength` 0.5, with the number of orbitals that are active, which can be lower than asked for:

| (T), $10^{-3}$ hartree | 60 asked for | 100 asked for | 200 asked for |
| --- | --- | --- | --- |
| Be | −0.553 with 60 | −0.606 with 99 | −0.634 with 200 |
| LiH | −0.150 with 59 | −0.159 with 100 | −0.165 with 200 |

With the measured settings at 0.28 it is −0.628 for Be (150 orbitals) and −0.160 for LiH (100).

**What no number shows** are the errors in `not_estimated`. For two electrons CCSD in a complete basis is exact, but a basis of gausslets is not complete; the cusp where two electrons meet converges slowly.

<a id="measured-errors"></a>
**Measured errors, measured for these four only**, with the [settings above](#measured-settings), without triples ([record](../verification/gausslet-cc.md#part-c-results)):

| $10^{-3}$ hartree | He | H2, 1.4 bohr | Be | LiH, 3.015 bohr |
| --- | --- | --- | --- | --- |
| CCSD correlation energy; its standard deviation | −42.0416; 0.0023 | −40.8553; 0.0124 | −93.6610; 0.0150 | −83.0087; 0.0124 |
| Less the exact energy | 0.003 | −0.010 | not known | not known |
| *Virtual space*: random error and what the correction leaves | 0.026 | 0.054 | 0.110 | 0.136 |
| *Diagonal rule* | 0.058 | 0.038 | 0.122 | 0.082 |
| *Basis and box*, with its uncertainties | 0.097 | 0.112 | 0.357, **estimated** | 0.308, **estimated** |

- *Less the exact energy:* the difference from [own variational values](../verification/gausslet-cc.md#part-c-results) for two electrons, less the limit of Hartree–Fock. For H2 the energy lies **below** it: the energy is no upper value. These are net differences, in which errors can cancel; take the rows below as the accuracy. H2 has one method for its exact energy and no second one to confirm it. No published value was compared.
- *Virtual space* is three standard deviations, `left`, and `second_order.left` times the ratio. At 0.28 **no** CCSD of the whole basis was made for any system: that `left` holds there is taken over from 0.5, for He also from 0.35. *Diagonal rule* is the estimate of the [second-order energy](mahoqc-gausslet-mp2.md#measured-errors); the error of CCSD was compared only in the selected active spaces at 0.5, with a finer grid in the place of complete integrals, and was smaller there. Limits set before the measurement: 0.2 and 0.4; both are met for all four.
- *Basis and box* contains the difference from the exact energy **plus** all uncertainties, the two rows above among them, so do not add the rows. The limit 0.4 is met for He and H2. For Be and LiH the difference is taken from the second-order energy, because no limit of CCSD was at hand: the number is **an estimate and was not judged**.
- *The printed standard deviation can be too small.* In five runs that were compared with the same method without random numbers, four differed by at most one deviation, but Be at `strength` 0.5 by 0.028, 3.9 deviations. The limit set before was 0.031, so this was near it. Sixteen vectors give the deviation only roughly. [Six other seeds](../verification/gausslet-cc.md#exit-seeds), tried afterwards for information, printed about twice this deviation of the ratio and missed by at most 1.2 of it.

These numbers are no bounds, and they say nothing about other systems. The error of the Hartree–Fock energy is [separate](mahoqc-gausslet-scf.md#errors-of-the-energy) and not contained: 0.043, 0.017, 0.240 and 0.109 for He, H2, Be and LiH.

**Precision.** Use `binary64`. In the [regression cases](../../regressions/G000006/README.md) another kernel of the BLAS library changed no energy by more than $5\times10^{-14}$ hartree there and $5\times10^{-6}$ in `binary32`. The wide types are for tests on small bases.

### Derivation

- CCSD of the active space [`GCL-EQ-001`](../formulation/gausslet/gausslet-cc.md#gcl-eq-001), with [`CC-EQ-018`](../formulation/cc/cc.md#cc-eq-018)–[`CC-EQ-020`](../formulation/cc/cc.md#cc-eq-020); triples [`CC-EQ-034`](../formulation/cc/cc.md#cc-eq-034); diagnostic [`CC-EQ-036`](../formulation/cc/cc.md#cc-eq-036).
- Residual in the whole basis [`GCL-EQ-002`](../formulation/gausslet/gausslet-cc.md#gcl-eq-002)–[`GCL-EQ-005`](../formulation/gausslet/gausslet-cc.md#gcl-eq-005); energies outside [`GCL-EQ-006`](../formulation/gausslet/gausslet-cc.md#gcl-eq-006), [`GCL-EQ-007`](../formulation/gausslet/gausslet-cc.md#gcl-eq-007).
- Result, ratio with deviations, and `left`: [`GCL-EQ-008`](../formulation/gausslet/gausslet-cc.md#gcl-eq-008), [`GCL-EQ-009`](../formulation/gausslet/gausslet-cc.md#gcl-eq-009), [`GCL-EQ-010`](../formulation/gausslet/gausslet-cc.md#gcl-eq-010). What is neglected: [`GCL-EQ-102`](../derivations/gausslet/gausslet-cc.md#gcl-eq-102); the deviation and its bias: [`GCL-EQ-106`](../derivations/gausslet/gausslet-cc.md#gcl-eq-106).
- [Design](../design/gausslet-cc.md), with the [program](../design/gausslet-cc.md#program) and [what was decided for it](../design/gausslet-cc.md#implementation-b).

### Basis

CCSD: [Purvis and Bartlett (1982)](../references/bibliography.md#purvis-bartlett-1982), DOI 10.1063/1.443164; (T): [Raghavachari et al. (1989)](../references/bibliography.md#raghavachari-1989), DOI 10.1016/S0009-2614(89)87395-6; both as for [`mahoqc-cc`](mahoqc-cc.md#ccsd). Gausslets and the two-index interaction: [White and Stoudenmire (2019)](../references/bibliography.md#white-stoudenmire-2019), DOI 10.1103/PhysRevB.99.081110, and the sources of [`mahoqc-gausslet-scf`](mahoqc-gausslet-scf.md#gausslet-hartree-fock). The residual in the whole basis, the ratio with its random vectors and the estimate `left` are derivations and choices of MahoQC.
Verification: [module](../verification/gausslet-cc.md#part-a-record) against a dense program with its own equations and, for coarse helium, CCSD of the whole basis; [program](../verification/gausslet-cc.md#part-b-record) against the module in every bit; [errors for four systems](../verification/gausslet-cc.md#part-c-results).
