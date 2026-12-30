# `mahoqc-gausslet-mp2`

Verified at M10

Compute the closed-shell second-order (MP2) energy in the basis of [gausslets](mahoqc-gausslet-scf.md#gausslet-hartree-fock) of a run of `mahoqc-gausslet-scf`, for the **whole** basis and without a list of its virtual orbitals, and write an [active space](#active-space) of natural orbitals with its integrals for later methods.

**Status.** Written in G5 part C of the [gausslet line](../../ROADMAP.md#gausslet-line) by an AI agent (2026-12-30), reviewed once by AI, corrected and accepted by the owner the same day. The line above names the last closed milestone of the main line, as on all pages; the last closed milestone of the gausslet line is G4, and this page belongs to G5, which is in progress.

**The errors of these energies have not been measured yet.** For He, H2, Be and LiH this is [planned](../verification/gausslet-mp2.md#long) as the next part of G5. Until then nothing here says how far an energy is from the limit of a complete basis.

## Usage

Two runs: the determinant, then its second-order energy. With the installed programs on `PATH`, the coarse helium atom of the page on [`mahoqc-gausslet-scf`](mahoqc-gausslet-scf.md), two seconds in all:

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
mahoqc-gausslet-mp2 - > mp2.json <<'JSON'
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
      {"atom":0, "angular_momentum":3, "exponents":[1.3, 3.6]}]},
  "numerics": {"scalar_type":"binary64"}
}
JSON
```

`results.energy.correlation` is −0.036892 hartree with an estimated standard deviation of 0.000012: −0.035944 in the space of the 46 given functions, and −0.000947 from one step in the whole basis of 1331 functions. The basis is coarse, and the energy is no result for helium.

[Samples](../../samples/G000005/README.md): this [helium](../../samples/G000005/gausslet-he-mp2/README.md), and [LiH](../../samples/G000005/gausslet-lih-mp2/README.md) with a frozen core and an active space.

<a id="input"></a>
## Input

The common sections `schema`, `system`, `numerics` and `output` ([rules](input-document.md)) and `gausslet_mp2`. *Required* keys have no default.

| Key | Type and default | Values |
| --- | --- | --- |
| `schema.name`, `schema.version` | string, integer, required | `mahoqc-input`, `2` |
| `system.geometry` (`unit`, `atoms` with `element` and `position`, or `file`) | object, required | The molecule **of the reference**: the same nuclei in the same order at the same positions, equal in every bit in bohr. Copy the section from the input of the reference |
| `system.charge`, `system.multiplicity` | integers, required | Those of the reference; a closed shell |
| `method`, `basis`, `symmetry`, `gausslet` | – | Refused: determinant and basis are those of the reference |
| `gausslet_mp2.reference` | string, required | Path of the output document of `mahoqc-gausslet-scf`, absolute or relative to the directory of the input. Its files must stand **beside it**. The run must have converged, with the [export](mahoqc-gausslet-scf.md#export-of-the-hamiltonian) of the Hamiltonian, which is the default there, and in the same scalar type |
| `gausslet_mp2.frozen_core` | integer, 0 | 0 to one below the number of occupied orbitals: so many lowest ones have no excitations |
| `gausslet_mp2.functions` | array of objects, required | [Functions](#choice-of-functions) that begin the space of virtual orbitals, one object for each shell with the next three |
| `gausslet_mp2.functions.atom` | integer, required | Nucleus, from 0 |
| `gausslet_mp2.functions.angular_momentum` | integer, required | 0 to 6; all $2\ell+1$ solid harmonics are taken |
| `gausslet_mp2.functions.exponents` | array of reals, required | At least one, positive, bohr$^{-2}$ |
| `gausslet_mp2.space` | integer, number of all given functions | At least 1. Largest number of natural orbitals that are kept for the step. A set of equal occupations is kept or dropped as a whole |
| `gausslet_mp2.random_vectors` | integer, 128 | 16 to 16777216 vectors for the [step](#one-step); 0 leaves it out, and the energy is that of the space alone |
| `gausslet_mp2.seed` | integer, 1 | 0 to 9223372036854775807. Equal seeds give equal random vectors in every scalar type |
| `gausslet_mp2.second_step_vectors` | integer, 8 (0 without `random_vectors`) | 4 to 16777216 vectors for the estimate of what the step leaves; 0 leaves it out. May be given without `random_vectors`, whose default is 128; with `random_vectors` 0 only 0 is accepted |
| `gausslet_mp2.active` | object, absent | Write an [active space](#active-space). Exactly one of the next two, and the third |
| `gausslet_mp2.active.orbitals` | integer | At least 1. Largest number of active virtual orbitals, sets as above |
| `gausslet_mp2.active.occupation` | real | Positive. The natural orbitals with at least this occupation. If the bound falls inside a set of equal occupations (within rounding), the whole set is left out, so that some orbitals just above it can be missing |
| `gausslet_mp2.active.integrals` | Boolean, false | Write $h$ and $(pq\vert rs)$ over occupied and active orbitals too |
| `gausslet_mp2.memory_mib` | integer, 2048 | 1 to 8796093022207. Limit of the [planned bytes](#memory) |
| `numerics.scalar_type` | string, required | `binary32`, `binary64`, `binary128`, `mpfr` as built; that of the reference |
| `numerics.precision_bits`, `numerics.threads` | integers, 256 and 1 | For `mpfr` 256 only, as for the reference; [backend threads](input-document.md#numerics) |
| `numerics.thresholds` | object, `{}` | Empty: this program has no input threshold |
| `output.directory`, `output.prefix`, `output.inline_limit` | string, string, integer | [Common rules](input-document.md#output). On standard input a prefix is needed with `active` only. `inline_limit` has no effect |

The echo `input` has every default filled in; without `active` it has no such member. Run it again with the same reference to get the same results and files.

<a id="choice-of-functions"></a>
**How to choose the functions.** They are Gaussians times solid harmonics around nuclei, taken at the sites of the grid. They only begin the calculation: the [step](#one-step) reaches the whole basis, and richer functions usually make the step, its uncertainty and what it leaves smaller. For each $\ell$ take a series of exponents, each about 2.5 to 3 times the one before, from the size of the outermost orbital to that of the innermost correlated one, and $\ell$ up to 3. Exponents much steeper than the grid resolves add nothing. Then read `step.left.magnitude`: if it is too large for your purpose, or the [warning](#warnings-errors-and-exit-status) comes, add functions. This is advice from trials of the development, not a measured recipe.

<a id="output"></a>
## Output

Version 3, `provenance.program` = `mahoqc-gausslet-mp2`. `provenance.data_files` has the document of the reference, kind `gausslet_reference`, and each of its files, kind `gausslet_reference_file`, in the order in which they are read (the orbitals last), with the SHA-256 of what was read. An error document lists those that were accepted before the error. `results` in this order:

| Member | Content |
| --- | --- |
| `energy` | `hartree_fock`, the total energy of the reference; `space`, the correlation energy in the kept space; `step`, the change by one step in the whole basis, or null; `correlation`, their sum; `total`; `kind`, `one_step` or `space`; `reason`, why there is no step, or null: `random_vectors` is 0, the kept space is the [whole empty space](#whole-empty-space), or the step vanishes for all 16 vectors that give its length. Hartree |
| `opposite_spin`, `same_spin` | The two parts of `correlation`, hartree |
| `pairs` | One entry for each pair of active occupied orbitals `i` ≤ `j`, counted from 0 by increasing level, frozen ones included. `singlet` and `triplet`, each with `space` and `step` (or null), hartree. `correlation` is the sum of singlet plus three times triplet, twice for `i` < `j` |
| `space` | Numbers of functions: `given`; left out as `occupied` (zero at every site, or in the occupied space) or `dependent` on others; `independent`; `kept`. `occupations`: natural occupations of all independent functions, decreasing |
| `step` | Null without a step. `lowering`, a positive number for a lower energy, and its `standard_deviation`, hartree; `length` $\theta$, a pure number; `random_vectors`; `length_vectors`, always 16; `seed`; `residual_in_space`: `largest` and `limit` of a test of the arithmetic, hartree; `left`: `lowering` of a second step, its `standard_deviation` and the estimated `magnitude` of all that the first step leaves, hartree, and `random_vectors`; or null |
| `active_space` | Null without the key. [Below](#active-space) |
| `not_estimated` | Names of errors that **no number of the output shows**: `basis_and_box`, `diagonal_rule`, `coulomb_sum`, `other_solutions`, and `virtual_space` if neither a second step nor the whole empty space judges the space |
| `statement` | A sentence on the meaning of the energy |
| `memory` | `planned_bytes`, `limit_bytes` |

`thresholds` has `reference_residual`, the limit for the residual of the orbitals that were read, and `level_gap`, the distance that the lowest virtual level must have from the highest occupied one, both in hartree.

<a id="files"></a>
**Files** only with `active`, always as files: `<prefix>.gausslet_active_orbitals.bin` and `<prefix>.gausslet_active_rotation.bin`, with `integrals` also `<prefix>.gausslet_active_one_body.bin` and `<prefix>.gausslet_active_two_body.bin`; `.txt` for `mpfr`. They get their names one after the other when everything is computed. A run that fails before leaves files of an earlier run as they were; after an I/O error during the renaming, files of both runs can stand side by side.

<a id="warnings-errors-and-exit-status"></a>
## Warnings, errors and exit status

One warning: `One step leaves about <x> hartree by its estimate, above 5e-05; the space of virtual functions is too poor for one step`. Warnings of the reference stand in its own document; read them too.

Exit 0 on success, 1 on [error](outputs.md#error-documents), without results. The first rows of the table, up to the output directory, come before any calculation with the operators. In errors of the reference the text begins with the name of its file and the place in it.

| Condition | Kind | Location |
| --- | --- | --- |
| Unknown, missing or wrong key; `method`, `basis`, `symmetry` or `gausslet`; both or none of `orbitals` and `occupation`; `second_step_vectors` above 0 with `random_vectors` 0 | `invalid_input` | The key |
| `Angular momentum above 6` | `unsupported` | The key |
| `Not a closed shell`; `No electrons` | `invalid_input` | `system.multiplicity`; `system.charge` |
| The reference is no successful output of `mahoqc-gausslet-scf`, not converged, without an export, of another scalar type or format; a file of it has another size or checksum | `invalid_input` | `gausslet_mp2.reference` |
| The reference or a file of it cannot be read | `io_failure` | `gausslet_mp2.reference` |
| `The nuclei or their positions in bohr are not those of the reference`; another charge | `invalid_input` | `system.geometry`; `system.charge` |
| `The calculation needs ... bytes by its plan ...` | `invalid_input` | `gausslet_mp2.memory_mib` |
| `Too many virtual functions for the scalar type`: more than 16383 given functions in `binary32`, for which its limit of linear dependence would reach one | `unsupported` | `gausslet_mp2.functions` |
| Output directory; no prefix | `io_failure`; `invalid_input` | `output.directory`; `output.prefix` |
| `Orbitals, operators and record of the reference do not belong together: ...`: the orbitals that were read do not give the recorded Fock matrix, residual or energy | `numerical_failure` | `gausslet_mp2.reference` |
| `No independent virtual function` | `invalid_input` | `gausslet_mp2.functions` |
| `The first set of equal occupations is larger than the cut`, for example three p functions with `space` 2; `No virtual orbital is kept` | `invalid_input` | `gausslet_mp2.space`, `gausslet_mp2.active.orbitals` or `gausslet_mp2.active.occupation` |
| `Lowest virtual level not above the highest occupied one by the gap`; `First active level not above the last frozen one by the gap` | `numerical_failure` | null |
| `Pair energy falls without limit along the step: ...`: the whole basis has an empty level below the occupied ones, so the reference is not the lowest solution | `numerical_failure` | null |
| `Kinetic energy too large for the step`: above about $10^7$ hartree in the basis, where the sum of the step would need more than 16 terms | `unsupported` | null |
| A number that is not finite, functions that are not orthonormal, a residual inside the space | `numerical_failure` | null |
| A file cannot be written or renamed | `io_failure` | `output.directory` |

<a id="limits"></a>
## Limits

- Closed shells, energies only. No open shells, gradients, densities or coupled cluster.
- *The reference* is taken as it is. The program tests that orbitals, operators and record belong together, not that the solution is the lowest one. An empty level below the occupied ones is found only if the functions or the random vectors see it.
- *Nuclei.* As for the reference: any charge runs.
- <a id="times"></a>*Time.* The step takes most of it: for each vector about $n(n_\tau+1)+n^3$ applications of the interaction with $n$ occupied orbitals and 7 to 11 terms $n_\tau$, and for each vector of the second step some twenty times more. The samples take seconds. A test program with the same library took 27 minutes on one thread for LiH with 127756 functions, 250 kept ones and the default numbers of vectors ([record](../verification/gausslet-mp2.md#part-b-lih)); this program was not run at that size yet.
- <a id="memory"></a>*Planned bytes* count the vectors, matrices and integrals at the moment with the most of them, before anything is applied. With `occupation` all kept functions are counted, since the number is not known yet. The integrals of $m$ occupied and active orbitals are about $m^4/8$ numbers: 0.11 GB in `binary64` for 102, 4.1 GB for 252. *Not contained:* reading the reference, the program and the libraries.

<a id="gausslet-mp2"></a>
## Second-order energy with gausslets

### Details

**What is computed.** With the two-index interaction of the reference, the second-order energy is a minimum over functions of two electrons, one for each pair of occupied orbitals. First the pairs are solved exactly in a small space of orthonormal functions, made from the given ones by taking the occupied space out. This is `energy.space`. It is an upper value of the energy of the whole basis **if all** empty levels of that basis lie above the occupied ones. The program tests this in the kept space only; that the reference converged does not prove it.

<a id="one-step"></a>
**One step.** What the small space lacks is seen from the residual of the pair equations in the whole empty space. One step along a preconditioned residual lowers the energy, for the whole basis at once, under the same condition. Its length and the lowering are traces of matrices over all functions, which are never formed: they are averages over vectors of random signs.

**The energy is therefore a random number.** `standard_deviation` is an estimate, from the scatter of the vectors, of the standard deviation of their mean. It is no bound: results of other seeds scatter, and two of them often differ by more than one deviation. It falls as the inverse root of `random_vectors` on average, not in each run. With all empty levels above the occupied ones the energy with the exact traces lies above that of the whole basis; a single result can lie below by its random error. The deviation holds for the length that was found with 16 vectors of its own and does not contain how this length varies. To see how results scatter, run with several values of `seed`. Choose the seed before the run and not by the result.

**What the step leaves.** A second step from other vectors shows a part of the rest. In [trials](../notes/gausslet/g5-gausslet-mp2-notes.md#second-pilot) of the development this was 94 to 99 % in usable spaces and 85 % in a very poor one, and 77 to 98 % in the poor spaces of the [small tests](../verification/gausslet-mp2.md#part-b-record); for full systems it is still to be tested. `left.magnitude` is $1.5(\mathcal L+3\hat\sigma)$ from its `lowering` $\mathcal L$ and its deviation $\hat\sigma$. This is an estimate and no bound. It is not subtracted from the energy.

<a id="whole-empty-space"></a>
**The whole empty space.** If the functions span all empty orbitals of a small basis and `space` removes none of them, nothing is left for a step: `kind` is `space` and the energy is that of the whole basis up to rounding.

**What no number shows.** The errors named in `not_estimated`. The basis has no functions for the cusp where two electrons meet, and second-order energies converge more slowly with the basis than Hartree–Fock energies. The shares of the error on the page of [`mahoqc-gausslet-scf`](mahoqc-gausslet-scf.md#errors-of-the-energy) belong to Hartree–Fock and say nothing here; those for the second-order energy are not measured yet.

**Precision.** In the [cases tested](../verification/gausslet-mp2.md#part-c-record) in `binary64` other roundings changed the energies by at most $4\times10^{-14}$ hartree, far below their random errors of $2\times10^{-4}$ and more; no full system was tested so. In `binary32` it was $5\times10^{-6}$. The wide types are for tests on small bases. In `binary32` the test that the reference belongs together is weak.

### Derivation

- Pair integrals and pair equation: [`GMP-EQ-001`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-001), [`GMP-EQ-002`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-002); energy by pairs and spins [`GMP-EQ-003`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-003), minimum [`GMP-EQ-004`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-004).
- Given functions [`GMP-EQ-010`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-010), energy in the space [`GMP-EQ-005`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-005).
- Residual [`GMP-EQ-006`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-006), step [`GMP-EQ-007`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-007), [`GMP-EQ-008`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-008), random vectors and deviation [`GMP-EQ-009`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-009), second step [`GMP-EQ-014`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-014). Derivations from [`GMP-EQ-101`](../derivations/gausslet/gausslet-mp2.md#gmp-eq-101) on.
- [Design](../design/gausslet-mp2.md), with the [program](../design/gausslet-mp2.md#program) and [what was decided for it](../design/gausslet-mp2.md#implementation-c).

### Basis

Second-order perturbation theory: [Pople, Binkley and Seeger (1976)](../references/bibliography.md#pople-binkley-seeger-1976), as for [`mahoqc-mp2`](mahoqc-mp2.md#conventional-mp2). Gausslets, map and interaction: the sources of [`mahoqc-gausslet-scf`](mahoqc-gausslet-scf.md#gausslet-hartree-fock), among them [White and Stoudenmire (2019)](../references/bibliography.md#white-stoudenmire-2019), DOI 10.1103/PhysRevB.99.081110. The step in the whole basis, its random traces and the second step are derivations of MahoQC.
Verification: [energy in the space](../verification/gausslet-mp2.md#part-a-record) against a dense program and `mahoqc-mp2` with the same functions, [step](../verification/gausslet-mp2.md#part-b-record) against exact traces and the whole basis of helium, [program](../verification/gausslet-mp2.md#part-c-record) against the module in every bit.

<a id="active-space"></a>
## Active space

### Details

The natural orbitals with the largest occupations span the active space; the orbitals in the file are those combinations that have levels, sorted by them. `active_space` has:

| Member | Content |
| --- | --- |
| `frozen`, `occupied`, `active` | Numbers of orbitals: frozen, all occupied, active virtual |
| `correlation` | Second-order energy in the active space alone, hartree. What it lacks, `energy.correlation` minus this, is the part outside |
| `nuclear_repulsion` | Of the reference, hartree; not contained in $h$ |
| `levels` | Of the occupied orbitals, then of the active ones, hartree |
| `occupations` | Natural occupations of all kept functions, decreasing; the first `active` of them belong to the space |
| `orbitals` | *File*, $[N,\text{active}]$, over the functions of the [export](mahoqc-gausslet-scf.md#export-of-the-hamiltonian) |
| `rotation` | *File*, $[n_o,n_o]$: canonical occupied orbitals = orbitals of the reference times this matrix |
| `order` | A sentence: how the next two are stored; null without `integrals` |
| `one_body` | *File*, $[m,m]$, $h$ over the $m$ occupied and active orbitals, hartree; or null |
| `two_body` | *File*, one list, $(pq\vert rs)$ in chemists' order over the same orbitals, hartree; or null |

Orbitals are numbered from 0: occupied ones by level, frozen ones first, then active ones. For $p\le q$, $r\le s$ and $pq\le rs$, with $pq=q(q+1)/2+p$, the element $(pq\vert rs)$ is number $rs(rs+1)/2+pq$ of the list. All others follow by symmetry. The orbitals are orthonormal, so that the overlap matrix is the identity. Signs, and rotations among orbitals of equal levels, are free.

After the second run above with `"active": {"orbitals": 13, "integrals": true}` in `gausslet_mp2` and `"output": {"prefix": "mp2"}`, this program, Python without packages, forms the correlation energy of the active space again:

```python
import json
from array import array

space = json.load(open("mp2.json"))["results"]["active_space"]
v = array("d", open(space["two_body"]["file"], "rb").read())  # binary64 on a little-endian computer
e, n = space["levels"]["values"], space["occupied"]


def pair(p, q):
    return max(p, q) * (max(p, q) + 1) // 2 + min(p, q)


def integral(p, q, r, s):
    return v[pair(pair(p, q), pair(r, s))]


energy = 0.0
for i in range(space["frozen"], n):
    for j in range(space["frozen"], n):
        for a in range(n, len(e)):
            for b in range(n, len(e)):
                g = integral(i, a, j, b)
                energy += g * (2 * g - integral(i, b, j, a)) / (e[i] + e[j] - e[a] - e[b])
print(round(energy, 12), round(space["correlation"]["value"], 12))
```

It prints −0.033714442432 twice.

### Derivation

Natural orbitals and cuts [`GMP-EQ-011`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-011), Hamiltonian of the active space [`GMP-EQ-012`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-012). [Design](../design/gausslet-mp2.md#interfaces).

### Basis

Density of the virtual functions as in the unrelaxed one of [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md#mp2-density-matrices), [Trucks et al. (1988)](../references/bibliography.md#trucks-1988). The two-index interaction and its one-body term, which the integrals contain: [White (2026)](../references/bibliography.md#white-2026), DOI 10.1063/5.0360287. [Verification](../verification/gausslet-mp2.md#part-b-record) of every element with a dense program, and of the energy with the solver and the second-order energy of the main line.
