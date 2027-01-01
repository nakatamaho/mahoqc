# G4 design: `mahoqc-gausslet-scf` and the export of the Hamiltonian

2026-12-29, accepted by the owner the same day with the [nine recommendations](../notes/gausslet/g4-executable-notes.md#owner-questions); no review by a second agent, since it changes documents only. Part A (line data, writer and reader of the export) is implemented, reviewed and corrected once, with [what it decided](#implementation-a) and its [record](../verification/gausslet-executable.md#part-a-record). Part B (the program) is implemented, reviewed and corrected once, with [what it decided](#implementation-b) and its [record](../verification/gausslet-executable.md#part-b-record). AI assistance: Pi, Claude Opus 5.6. [Notes](../notes/gausslet/g4-executable-notes.md) with sources, pilot and owner decisions, [verification plan](../verification/gausslet-executable.md). It joins the modules of [G2](gausslet-product.md) and [G3](gausslet-rhf.md) through their public headers.

No new mathematics: every number that the program writes is defined in the formulations of [G1](../formulation/gausslet/mapped-integrals.md), [G2](../formulation/gausslet/product-basis.md) and [G3](../formulation/gausslet/gausslet-rhf.md). So there is no new equation ID, derivation or formulation.

<a id="files"></a>
## Placement

| Place | Content | Part |
| --- | --- | --- |
| [`modules/gausslet/data/`](../../modules/gausslet/data/README.md) | [Line data](#line-data): one JSON file for each precision, with a provenance record. Data only, no code of the module changes | A |
| [`apps/common/gausslet_line.hpp`](../../apps/common/gausslet_line.hpp) | A line from these data | A |
| [`apps/common/gausslet_data.hpp`](../../apps/common/gausslet_data.hpp) | Writer and reader of the [export](#format), both on `HamiltonianData` | A |
| [`apps/gausslet_scf/`](../../apps/gausslet_scf/main.cpp) | The program | B |
| `io` | The section name `gausslet` in the list of optional sections; nothing else | B |

The name follows the rule `mahoqc-<module>`; `gausslet_scf` is the module that solves the problem. `gausslet_product` gets no program of its own: its result is the export of this one. Writer and reader stand in `apps/common`, because the modules read no file and a later correlated program needs the same reader. No module of G0 to G3 changes.

<a id="input"></a>
## Input

The common [input document](input-output-schema.md#input-document), version 2, with the additional section `gausslet`. Lengths in this section are in bohr, whatever the unit of the geometry is. *Required* keys have no default, because the owner has chosen none.

| Key | Type, default | Values and meaning |
| --- | --- | --- |
| `method.name` | string, required | `rhf` |
| `method.max_iterations` | integer, 40 | at least 1; updates of the trial space |
| `gausslet.line` | string, required | name of the [line data](#line-data): `w652-1`, that is W652, one stage, unit width |
| `gausslet.strength` | real, required | $\gamma_0$ |
| `gausslet.core_factor` | real, required | $f_{\rm c}$ in $c_A=f_{\rm c}\gamma_0/Z_A$ |
| `gausslet.spacing` | real, required | outer spacing $\ell$ |
| `gausslet.box` | object, required | exactly one of `margin` (real, $B$) and `sites` (three pairs of first and last label, for small tests) |
| `gausslet.on_sites` | string, required | `both` or `first`, for all axes; of the centers of the map, not of all nuclei ([meaning](gausslet-product.md#centers)) |
| `gausslet.integral_bits` | integer, required | goal $2^{-b}$ of the integrals, below the precision of the type |
| `gausslet.more_sites`, `gausslet.more_nodes` | integers, 0 | 0 to 4096, the [reserves](gausslet-integrals.md#pair-decisions-1226) of G1 |
| `gausslet.coulomb_sum` | object, required | `tolerance`, `range` (bohr), `last_node` ($\mathrm{bohr}^{-1}$), all required |
| `gausslet.start` | array, required | objects `atom` (from 0) and `exponent` ($\mathrm{bohr}^{-1}$), [`GRH-EQ-008`](../formulation/gausslet/gausslet-rhf.md#grh-eq-008) |
| `gausslet.least_shift` | real, 0.125 | $\tau_{\min}$ in hartree; it influences the path, and so possibly the stationary point that is reached |
| `gausslet.max_vectors` | integer, larger of 24 and $6n_o$ | at least $3n_o$; limit of the trial space |
| `gausslet.memory_mib` | integer, 1024 | limit of the [planned bytes](#memory) |
| `gausslet.export` | object, `{}` | `hamiltonian` (Boolean, true), `dense` (Boolean, false), `dense_mib` (integer, 64; limit of **one** matrix) |
| `numerics.thresholds.gausslet_residual` | real, $e^{3/8}$ hartree | $\tau_{\mathcal R}$, see [below](#threshold) |

`system`, the rest of `numerics` and `output` are the common ones. `basis` and `symmetry` are refused with a text that this program does not use them; silence would suggest that they had an effect. The echo has all defaults filled in.

<a id="threshold"></a>
**Default of the threshold.** $e=2^{1-p}$ is the spacing at one. The rule $\tau_{\mathcal R}=e^{3/8}$ gives

| Type | $\tau_{\mathcal R}$, hartree | Smallest value that is [admitted](gausslet-rhf.md#solver) with 24 vectors, $48\cdot8e^{3/4}$ |
| --- | --- | --- |
| binary32 | $2.5\times10^{-3}$ | $2.46\times10^{-3}$ |
| binary64 | $1.3\times10^{-6}$ | $7.0\times10^{-10}$ |
| binary128 | $2.3\times10^{-13}$ | $2\times10^{-23}$ |
| MPFR, 256 bits | $1.7\times10^{-29}$ | far below |

The energy is second order in the residual, so its error follows $e^{3/4}$. *How binary32 is chosen:* the small problem with 24 vectors is solved to $8e^{3/4}$ at best, so a threshold below the last column is refused and not clamped (with 12 vectors the limit is $1.2\times10^{-3}$). It need not be smaller either: with the smallest curvature $\lambda_1$ of the four systems, 0.158 hartree for LiH, the last bound of [`GRH-EQ-009`](../formulation/gausslet/gausslet-rhf.md#grh-eq-009) is $8\times10^{-5}$ hartree, below the [estimated rounding](gausslet-rhf.md#allowance) of the energy in this type ($1.7\times10^{-4}$ for He). With more than 24 vectors in binary32 the default is not admitted; the error says so and asks for `max_vectors` or the threshold. G3 used $10^{-6}$ in binary64.

<a id="refusals"></a>
**Refusals of systems.** Closed shells only. An odd number of electrons or another multiplicity than one is refused before any integral, neutral H too. All scalar types of the build are admitted for every size. Time is not limited: a full system in binary128 takes [much longer](../notes/gausslet/g4-executable-notes.md#pilot) than in binary64, and the manual gives the times.

<a id="order"></a>
## Order of a run

1. Settings, numerical context, whole input, echo.
2. Molecule and closed shell; keys of `gausslet` with their ranges.
3. Line from the data; plan; [memory](#memory); output directory and prefix. No integral before this point.
4. One-body factors, interaction, solution.
5. `export_hamiltonian`, which [reads its own result](gausslet-product.md#implementation-d); files under temporary names.
6. Final names, one after the other, by the [common rule](side-car-format.md#names-and-location); output document.

A failure before step 6 leaves files of an earlier run as they were.

<a id="memory"></a>
**Memory.** The plan and `closed_shell_sizes` give all sizes before allocation. The planned bytes are the larger of (factors + solver) and (three times the factors + orbitals + requested dense matrices, [three](gausslet-product.md#implementation-d) of them for both), each checked against overflow. *Not contained:* the program, tables of the integrals, buffers of the back end. For LiH in binary64 the plan is near 100 MiB.

<a id="output"></a>
## Output

`mahoqc-output`, version 3, unchanged; `results` in this order:

| Member | Content |
| --- | --- |
| `energy` | `total`, `nuclear_repulsion`, `one_electron`, `two_electron`, `kinetic`, `coulomb`, `exchange`, hartree ([`GRH-EQ-002`](../formulation/gausslet/gausslet-rhf.md#grh-eq-002)) |
| `electron_counts` | `n_alpha`, `n_beta` |
| `orbitals.spatial` | **Occupied** ones only. `energies`: eigenvalues of the symmetric part of $\epsilon_{ab}$; `occupations`; `fock`: $\epsilon_{ab}$ as computed, $[n_o,n_o]$; `coefficients`: file, $[N,n_o]$, dimensionless. The columns are those of the solver and not rotated afterwards, so that every number of the solution belongs to exactly them |
| `solver` | `outcome` (always `converged`), `residual`, `updates` (one row each: `vectors`, `restarted`, `accepted`, `energy`, `residual`, `inside`, `noise`, `occupied`, `empty`; what was not reached is null), `applications` |
| `error_estimates` | [below](#errors) |
| `basis` | `functions`; for each axis the centers, core sizes, strength in effect, spacing, sites, and for each nucleus the distance from the nearest **kept** site in sites; `line` |
| `hamiltonian` | the [export](#format), or null if not requested |
| `memory` | `planned_bytes`, `limit_bytes` |

`thresholds` has `gausslet_residual`, and `small_problem_gradient` and `energy_allowance`, which follow from it and the type. `provenance.data_files` has an entry of the kind `gausslet_line` with name, file and SHA-256.

<a id="errors"></a>
### What the user is told about errors

`error_estimates` has numbers for what the run can estimate and names for what it cannot:

| Member | Content |
| --- | --- |
| `arrays` | `kinetic`, `attraction`, `metric`, `interaction`, `weights`, their sum `total` ($u_E$ of [`GRH-EQ-107`](../derivations/gausslet/gausslet-rhf.md#grh-eq-107)), hartree |
| `orthonormality`, `convergence` | hartree; the second is $\eta_{\rm c}$, an estimate and no bound |
| `rounding` | `typical`: the [estimate](gausslet-rhf.md#allowance) $s$ of the last energy, which assumes that errors cancel; `energy` and `residual`: the [cautious ones](gausslet-rhf.md#rounding) without cancellation, null if withheld. For the 50653 functions of He in binary32 the cautious one is 18 hartree, larger than the energy, and guarantees nothing there; for a small basis it can be far below the energy |
| `not_estimated` | always `["basis_and_box", "diagonal_rule", "coulomb_sum", "other_solutions"]` |
| `statement` | a fixed sentence: the energy contains the errors named in `not_estimated`, no number in this record shows them, and `converged` means a small computed residual, not a proved minimum |

The program prints no error for the four systems that G3 has measured, and no sentence that extends them to others. The [shares](../verification/gausslet-rhf.md#e-shares) stand in the manual, with systems, settings and the words *measured for these four only*.

<a id="format"></a>
## Format of the export

`results.hamiltonian` and its files hold all [members](gausslet-product.md#export) of `HamiltonianData`, nothing more and nothing less. It begins with

```json
{ "format": { "name": "mahoqc-gausslet-hamiltonian", "version": 1 } }
```

- *Version.* An integer of its own, independent of the output schema. It increases when a member, an index order or a **formula of an exported number** changes, because the reader compares error fields and norms in every bit. A reader accepts one version.
- *Names.* The groups are those of the table of G2, in lower case: `system`, `line`, `axes`, `sets`, `metric`, `sum`, `one_body`, `interaction`, `conventions`, `errors`, `dense`. The fixed sentences of G2 are written as they are; among them is the rule of the interaction with the one-body term of the self-interaction. `interaction.status` is always `present` here, because the program needs the interaction; the reader accepts the other two as well.
- *Arrays* as [quantities](input-output-schema.md), first index fastest:

| Quantity in the file name | Shape | Type | Unit |
| --- | --- | --- | --- |
| `gausslet_orbitals` | $[N,n_o]$ | array type | dimensionless |
| `gausslet_overlap_<s>`, `gausslet_kinetic_<s>` | $[n,n]$ | array type | dimensionless; hartree |
| `gausslet_gaussian_<s>` | $[n,n,K,\text{projections}]$ | array type | dimensionless |
| `gausslet_pair_<s>`, **not** divided by the weights | $[n,n,K]$ | array type | bohr |
| `gausslet_one_body_records_<s>`, `gausslet_pair_records_<s>` | $[\text{fields},\text{matrices}]$ | record type | as named by `fields` |
| `gausslet_dense_one_body`, `gausslet_dense_interaction` | $[N,N]$ | array type | hartree |

  `<s>` numbers the distinct sets from 0; `axes[i].set` names that of an axis. These arrays are always files. Sites, weights, terms of the sum, numbers of the line, integer parts of the records and norms are always inline: at most a few thousand numbers.
- *Precision.* Nothing is rounded: files hold the binary numbers, and decimal text reads back to the same value ([rules](scalar-types.md#output)). The record type of binary32 is binary64; the description of each file states its type.
- *Checksum.* Each file has its SHA-256 in its description. The document has none of its own, since a document cannot contain its digest; who archives the export adds one.

**Order and elements.** Function $\mathbf i$ has the position $i_x+n_x(i_y+n_yi_z)$, [`GPB-EQ-001`](../formulation/gausslet/product-basis.md#gpb-eq-001). $h$ follows from the files by [`GPB-EQ-004`](../formulation/gausslet/product-basis.md#gpb-eq-004), $\mathcal V$ by [`GPB-EQ-006`](../formulation/gausslet/product-basis.md#gpb-eq-006). $E_{\rm nuc}$ is a number of its own and not in $h$.

**Sizes** at the candidate settings with 95 terms, binary64; twice as much in binary128, about ten times as text in MPFR with 256 bits:

| System | $N$ | Factors, MB | Orbitals, MB | One dense matrix, GB |
| --- | --- | --- | --- | --- |
| He | 50653 | 2.1 | 0.41 | 21 |
| H2, 1.4 bohr | 71874 | 11.7 | 0.57 | 41 |
| Be | 79507 | 2.8 | 1.3 | 51 |
| LiH, 3.015 bohr | 127756 | 15.8 | 2.0 | 131 |

A dense matrix is therefore for small tests only: the default limit of 64 MiB admits 2896 functions in binary64. Above it the run is refused before any integral.

<a id="reader"></a>
### How a reader checks it

`read_hamiltonian(document, directory)` returns `HamiltonianData` for the scalar type of the process, and `rebuild_factors` makes all operators from it. In this order:

1. Name and version of the format, type and precision; exact members, no unknown ones.
2. For each file name, size, SHA-256 and finite numbers, by the [reader of `io`](side-car-format.md#reading).
3. The [relations of G2](gausslet-product.md#checks), unchanged, in `rebuild_factors`.
4. Three tests that G2 left open, because they need the line or the map. (a) The numbers of the line are those of the named [line data](#line-data), bit by bit. This closes *the name of the bank is not tested*. (b) For each site $x_j$ with the radius $r_j$, the label $j$ lies between $u_\nu(x_j-r_j)$ and $u_\nu(x_j+r_j)$, and $|u_\nu(x_j)-j|$ is at most $r_j$ times the largest density in this interval, both up to the estimate of the map for its own evaluation, with $u_\nu$ of the exported map [`GCM-EQ-001`](../formulation/gausslet/mapped-integrals.md#gcm-eq-001). Why two conditions is [below](#implementation-a). (c) The condition [`GPB-EQ-007`](../formulation/gausslet/product-basis.md#gpb-eq-007) with this map and line.

Test (b) was left to G4 at the [closure of G2](../verification/gausslet-product.md#exit-criteria). All three need a few evaluations for each site and no integral, and are done always. *Still not seen:* a changed element of a factor in a document whose checksum was adapted too. Programs in other languages need steps 1 and 2 only; the manual has an example without packages.

<a id="implementation-a"></a>
### Clarified in implementation (G4 part A)

- *Members.* Each group has the names of the members of G2 in lower case. Lengths, energies and other numbers with a unit are quantities, one-dimensional arrays with a unit too; numbers without a unit are plain. New [unit names](units-and-constants.md#unit-names) are `square_root_bohr`, `reciprocal_bohr`, `reciprocal_bohr_squared`, `bohr_squared` and `mixed`. What is absent is `null`: `sum.request`, `interaction.operator` (rule and pair factors), `errors.sum`, `errors.interaction`, `axes[i].map.strength`, `dense.one_body`, `dense.interaction`.
- *Record of the weights.* Its `largest` and `scale` are quantities in `square_root_bohr` like the weights, its other numbers are relative or steps in $u$. All other inline numbers without a unit were compared with their definitions: none has a dimension.
- *Records.* `sets[s].records` has one record for each matrix: overlap, kinetic, then the Gaussian factors, exponent before projection; `pairs[s].records` one for each exponent. `fields` names the rows of the file `numbers`, whose unit is `mixed`: `largest` and `scale` have the unit of the matrix, all others none. Each count (`nodes`, `halo`, …) and the flag `halved` is a list over the matrices in the document. The record of the weights is not one of a matrix and stands in the document.
- *Orbitals* are no member of `HamiltonianData`; `stage_orbitals` writes their file and the program puts its description into `results.orbitals`.
- *Names of files.* The name must end with that of its quantity, `.gausslet_kinetic_0.bin`. So the files of two sets of equal size cannot be exchanged with their checksums.
- *One list of members* serves writer and reader. It cannot show two names that are exchanged in both, so the tests have a [list of their own](../verification/gausslet-executable.md#part-a-record).
- *Files* are complete and closed when `write_hamiltonian` returns, under temporary names; the caller publishes them.
- *Step 3 inside the reader.* `read_hamiltonian` calls `rebuild_factors` and drops the factors, because the tests of step 4 need lengths that belong together. A caller that wants operators calls it again. Errors of step 3 have no location, all others that of the member.
- *Test (a)* finds the line data by bank and precision, assembles the line and compares every number, also those that `assemble` derives. A process with an MPFR precision other than 256 bits therefore reads no export.
- *Test (b)* has two conditions, because each alone fails. For a correct site the true position $x^\ast$ with $u(x^\ast)=j$ has $|x-x^\ast|\le r$. $E$ is the evaluation estimate [`GCM-EQ-109`](../derivations/gausslet/mapped-integrals.md#gcm-eq-109).
  1. *Interval.* $u$ increases, so $u(x-r)\le j\le u(x+r)$ for every radius. It is blind if $r$ is below the distance of neighboring numbers, because $x\pm r$ are then rounded to $x$ or a neighbor: at $2^{21}$ bohr in binary64 it accepted a site moved by 13 radii.
  2. *Slope.* By the mean value theorem $|u(x)-j|\le r\max\kappa$ over the interval. No point of it is nearer to $X_A$ than $n_A=\max(0,|x-X_A|-r)$, and each term of the density in [`GCM-EQ-001`](../formulation/gausslet/mapped-integrals.md#gcm-eq-001) falls with the distance, so $\max\kappa\le\frac1\ell+\frac1\gamma\sum_A(n_A^2+c_A^2)^{-1/2}$. No end is formed. The density at $x$ alone is no bound: with it correct data of binary32 were refused, because a radius need not be small (at $2^{21}$ bohr its numbers are 0.25 bohr apart, more than the sites near a nucleus).

  *Rounding:* $n_A$ is rounded downward, the bound of the density enlarged by $1+2^{-10}$, far more than its few roundings for each center, the sum with $E$ upward, the ends of the interval outward. So correct data are accepted, as far as $r$ and $E$ are right; both are estimates.
  *What is refused.* A site moved by $m$ radii is at least $(m-1)r$ from $x^\ast$. While $r$ is small against the core sizes, $\kappa$ hardly changes there, and because $r\kappa\ge E$ the slope condition refuses from $m$ a little above 4. For a radius larger than about twice a core size (binary32 only) it can be too weak, and the interval decides.
  *Large coordinates.* There is no size from which on a visible move is overlooked: tested up to $2^{30}$ bohr in all types. But a move by ten radii can be **no change of the number**, if $10r$ is less than half the distance to the next one. In all types but binary32 $r\kappa$ is at least about $\epsilon(4|x|/\ell+q)$ with $q=5$, 9 and 4 for 53, 113 and 256 bits, so for one center this needs $\kappa>40/\ell$ and a coordinate beyond about $10q/(\kappa-40/\ell)$ bohr, which is 1.8 to 4.2 bohr for He with the candidate settings. The condition is necessary; where it first happens depends on the number. In binary32, with radii from binary64, it can happen at any size. The next number is then more than ten radii away, and a move to it is refused.
- *Test (c)* uses the function of G2 for the condition, only if there is an interaction.
- *Byte order.* Files are little-endian everywhere: the [writer and reader of `io`](side-car-format.md) reverse the bytes on a big-endian machine, checksums are those of the bytes in the file, and line data and document are text. This was never run on such a machine.
- *Another processor.* The numbers that must return in every bit come from sums, products, quotients and roots, without fused operations; the inverse hyperbolic sine of (b) and the weights of the sum have tolerances. A small export from the development host is [stored](../../apps/common/tests/data/gausslet-export/README.md) and read by a default test everywhere.

<a id="implementation-b"></a>
### Clarified in implementation (G4 part B)

- *Order.* The refusal of `basis` and `symmetry` and the section `method` come first, then the molecule and the closed shell, then the keys of `gausslet` in the order of the table, last the threshold. An error document has the complete echo if all keys were good.
- *Ranges that the table does not have.* `max_vectors` at most 65536, `memory_mib` and `dense_mib` at least 1 and representable in bytes. `dense` without `hamiltonian` is refused, because it would have no effect.
- *Keys of the refusals of modules.* The modules know no keys, so the program finds the key by a part of their text; kind and text stay as they are. The [tests](../verification/gausslet-executable.md#part-b-record) fix each one, so that a changed text is noticed. The solver drops starting functions that depend on others; too few that remain are found after the integrals only.
- *Sites beyond the line*, 4096 on each side, are refused before the integrals with the key `gausslet.box`; the module would do it in the preparation. Given sites are tested before the plan, because the plan would refuse some of them for the range of the sum or without a key; those from a margin after it.
- *Nearest site.* `ProductPlan` has the distance of a nucleus from the nearest integer of its map, also if the box has no such site. The program gives and warns of the distance from the nearest site between the first and the last one; for a nucleus inside the box both are the same number.
- *Planned bytes.* Factors are $S$, $T$, $I$, $P$ and the grouped arrays of the plan, solver the total of `closed_shell_sizes`. A size that is not representable is reported as above the limit.
- *Threshold.* $e^{3/8}$ is formed by three square roots and two products, so it is the same number with every library. `small_problem_gradient` is $\tau_{\mathcal R}/(2m)$ with $m$ = `max_vectors`, the smallest one possible; the solver takes the present number of vectors for $m$ and need not reach it. `energy_allowance` is $4\tau_E$, without the rounding of the two energies, which `noise` has for each update.
- *58 atoms in binary32.* The [limit of `system`](system.md#precision) holds here too, `invalid_input` at `system.geometry`. It is found with the nuclear repulsion, that is after the integrals.
- *Applications.* `applications` has `one_body`, `interaction` and, apart, `rounding` with the same two for the estimate of the rounding.
- *Publication.* Hamiltonian and orbitals are written under temporary names, then the whole document is formed, then the files get their names, those of the Hamiltonian first and the orbitals last.
- *Warnings.* Numbers in them are cut to four digits. Those on nuclei and elements are known before the integrals and stand in the error document of a later failure too.
- *Common tools.* The [regression harness](regression-harness.md#gausslet-checks) admits the error records of binary32 as binary64. [`check-manual.py`](../../tools/check-manual.py) does not take the members of line data and export for input keys.

<a id="for-cc"></a>
### What a later coupled cluster takes from it

| Needs | Has |
| --- | --- |
| $E_{\rm nuc}$, electron counts, metric | numbers; the metric is the identity, its defect is an error field |
| $h$ and $\mathcal V$ on any vectors | `OneBody` and `Interaction` on the rebuilt factors |
| Reference determinant | occupied orbitals and $\epsilon_{ab}$ |
| $(pq\vert rs)$ over chosen orbitals | one action of $\mathcal V$ for each pair $pq$, then inner products; no four-index array of the full space |
| Two-body operator | the [fixed sentence](gausslet-product.md#export) on its order and on the one-body term, [`GRH-EQ-003`](../formulation/gausslet/gausslet-rhf.md#grh-eq-003) |

**There are no virtual orbitals in the export**, and there will be none from this program: the solver never has them, and $N-n_o\approx10^5$ of them are useless for a coupled cluster. A correlated method must choose its reduced space and give it an [error budget of its own](../notes/gausslet/g1-mapped-integrals-notes.md). The error of the diagonal rule was measured for occupied orbitals only and says nothing about correlated ones.

<a id="line-data"></a>
## Line data

The amplitudes come from the MPFR preparation of [G0](gausslet.md); no other build can make them. The [complete set](gausslet-integrals.md#without-mpfr) that G1 asks for is stored in the repository:

| File | For | Size as hexadecimal text |
| --- | --- | --- |
| `w652-1-p53.json` | binary32 and binary64 | 44 kB |
| `w652-1-p113.json` | binary128 | 84 kB |
| `w652-1-p256.json` | MPFR with 256 bits | 301 kB |

- *Content.* Name of the bank, width, stages, spacing, domain, budgets, bounds of the preparation, fine overlaps, amplitudes: the numbers that `receive` and `assemble` take, each as an exact significand and exponent. They are not rounded values of the target type. The text `-1a3p-7` means $-\mathrm{1a3}_{16}\times2^{-7}$; format `mahoqc-gausslet-line`, version 1.
- *Origin.* [`integrate_gausslet.py`](../../tools/symbolic/integrate_gausslet.py) with the G0 program already writes these numbers for the tests; [`convert-gausslet-line.py`](../../tools/convert-gausslet-line.py) converts them. The record beside the files has the command, the commit, the versions of MPFR and compiler and the SHA-256 of each file. The filter is computed by MahoQC and copied from no paper.
- *In the program.* The build puts the bytes of the files into the executable. There is no search path, no environment variable and no installed file that can be missing or exchanged. All files are built into every program that uses them, also those for types that the build does not have. The program hashes the bytes and records the digest.
- *Checks.* [A repository check](../../tools/check-gausslet-line.py) compares digests and form. In builds with MPFR a test makes the data again and compares every number. `assemble` tests the set at each run.
- *MPFR above 256 bits* is refused as `unsupported` at `numerics.precision_bits`: the fine overlaps are cut for 256 bits.

<a id="messages"></a>
## Warnings, errors, exit status

| Warning | When |
| --- | --- |
| `Stability of the RHF solution was not tested` | always |
| `Nucleus <a> is <d> sites from the nearest site of axis <x>; the shares of the error were not measured for such a basis` | a distance above $2^{-10}$ |
| `Element <X>: the settings were measured for charges up to 4 only` | $Z>4$ |
| `binary32: the typical rounding of the energy is <s> hartree` | binary32 |
| `An empty level of the trial space lies below an occupied one; try another start` | in the last update |

Exit status 0 with `success`, otherwise 1 with an error document. A failure before step 6 of the [order](#order) leaves no new file; one in step 6 can leave some, by the [common rule](side-car-format.md#names-and-location):

| Condition | Kind | Location |
| --- | --- | --- |
| Unknown, missing or wrong key; `basis` or `symmetry` present; both or none of `margin`, `sites` | `invalid_input` | the key |
| No closed shell; no electrons | `invalid_input` | `system.multiplicity` or `system.charge` |
| Threshold not admitted with this type and `max_vectors` | `invalid_input` | `numerics.thresholds.gausslet_residual` |
| `both` with more than two centers, alignment impossible, a sum without two regular nodes, range below the diagonal of the box, more start functions than vectors | as the modules say | the key |
| Planned bytes or a dense matrix above the limit, with both numbers in the text | `invalid_input` | `gausslet.memory_mib`, `gausslet.export.dense_mib` |
| No line of this name; no line for this precision | `invalid_input`; `unsupported` | `gausslet.line`; `numerics.precision_bits` |
| Integral not to its goal, weight refused, number not finite | `numerical_failure` or as the modules say | null, axis in the text |
| `limit_reached` or `stalled`, with reason, updates, residual and last accepted energy in the text | `not_converged` | null |
| File or directory | `io_failure` | `output.directory` |

A solution that is not converged is never written as a result.

<a id="manual-outline"></a>
## Outline of the manual page

`docs/manual/mahoqc-gausslet-scf.md`, written with the program in part B:

1. *Usage*, with the small He input and its energy.
2. *Input*, the table above; how to choose the model, with the candidate settings as an example and not as a recommendation.
3. *Output*, members, files, reading them in Python.
4. *Warnings, errors, exit status*.
5. *Limits:* closed shells; no gradient, correlation or symmetry; times and memory by type and system.
6. Feature *Gausslet Hartree–Fock*, with Details (errors of the four systems, what is not estimated), Derivation (G1 to G3) and Basis (citations, verification).
7. Feature *Export of the Hamiltonian*, likewise.

`README.md`, `outputs.md`, `precision.md`, `input-document.md` and `installation.md` of the manual get their lines in the same part.
