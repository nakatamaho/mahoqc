# `mahoqc-ci`

Verified at M10

Run `mahoqc-ci input.json > result.json` or use `-` for stdin. Start with a
[restricted SCF input](mahoqc-scf.md#input) and add `"ci":{"method":"fci"}`
for a small full-CI calculation. **Read `results.ci.roots` for CI energies.**
`results.energy.total`, densities and orbital files still describe HF.
See the worked inputs for [CI](../../samples/M000007/README.md) and
[density matrices](../../samples/M000008/README.md), and the regression cases of
[M7](../../regressions/M000007/README.md) and [M8](../../regressions/M000008/README.md).

<a id="input"></a>
## Input

The [common document](input-document.md) plus a required `ci` object.
Names are case sensitive. The [SCF precision limits](precision.md) apply,
including at most 58 atoms in binary32. No other calculation accepts this section.

| Key | Type, default and limits |
| --- | --- |
| `ci.method` | Required string: `cis`, `cisd`, `casci` or `fci`. |
| `ci.multiplicity` | Integer, defaults to `system.multiplicity`. Target twice total spin plus one, from one through active electron count plus one, with attainable spin parity. |
| `ci.twice_ms` | Integer, defaults to `ci.multiplicity` minus one. Twice the spin projection, from minus twice the target spin to plus twice that spin in steps of two. |
| `ci.species` | String: one blocking label, or `all`. Default `all` for CIS, otherwise the reference label (product of open orbital labels). Try `all` when changing spin. |
| `ci.roots` | Positive integer, 1. Per label, not a global cap. An explicit label must supply that many states of the target spin; `all` returns up to this many from each, including zero from empty blocks. |
| `ci.frozen_core` | Integer, 0 through the number of closed orbitals, default 0. Freeze that many lowest closed pairs. Forbidden for CASCI. |
| `ci.active_electrons`, `ci.active_orbitals` | Integers, required only for CASCI and forbidden otherwise. The omitted electrons must form whole closed pairs. Keep every remaining occupied orbital including all open orbitals; fill the requested size with the lowest available virtuals. No explicit lists. |
| `ci.solver` | String, `auto` (dense up to 1024 determinants per block for binary32/64, 256 for binary128/MPFR; Davidson above), `dense` or `davidson`. |
| `ci.max_iterations` | Positive integer, 100, Davidson only. |
| `ci.memory_mib` | Integer, 1024, range 1–8796093022207 MiB. See [memory](#memory). |
| `ci.leading_determinants` | Nonnegative integer, 5. Return at most this many per root; zero disables the list. |
| `ci.write_integrals` | Boolean, false. Write both [active arrays](#output) for [FCIDUMP](mahoqc-fcidump.md). |
| `ci.density` | Object, absent by default. Compute [reduced density matrices](#reduced-density-matrices) of every returned root; `{}` selects the defaults below. |
| `ci.density.max_order` | Integer 1 to 4, default 2. All orders up to it are computed. |
| `ci.density.write` | Array of distinct orders from 1 to `max_order`, default empty. Orders to write to [files](#density-files). |
| `ci.density.three_index` | Boolean, false. Report the conditions T1, T2 and T2'; needs `max_order` at least 2. |
| `ci.density.transitions` | Boolean, false. One-particle transition matrices of all pairs of returned roots, one file for each pair whatever `write` contains. |
| `numerics.thresholds.ci_residual`, `numerics.thresholds.ci_energy_change` | Finite reals in hartree, at least working epsilon $e$. Defaults $8e^{3/4}$ for final residual norms and $16e^{4/5}$ for Davidson Ritz changes. No `numerics.thresholds.ci` object. |

### Reference and replay

Use the [SCF options and defaults](mahoqc-scf.md#input) with these restrictions:

| Key | Meaning |
| --- | --- |
| `schema.name`, `schema.version` | Required string `mahoqc-input` and integer 2. |
| `system.geometry`, `system.charge`, `system.multiplicity` | Required integer charge and multiplicity and geometry object (`file` for XYZ or `atoms` with `element` and `position`, `unit` angstrom by default or bohr). The multiplicity here is for HF. |
| `method.name`, `method.max_iterations` | Required string `rhf` (singlet) or `rohf`; integer at least 2, default 200. |
| `method.guess` | Object, default core. `method.guess.kind` string `core` or `restart`; for restart supply exactly one of `method.guess.file` (successful version-3 `mahoqc-scf` output path) and `method.guess.record` (archived object). |
| `basis.shells`, `basis.name`, `basis.functions` | [Named basis](mahoqc-integrals.md#the-basis-section) string or array of shells (`atom`, `angular_momentum`, `exponents`, `coefficients`); function string `spherical` (default) or `cartesian`. |
| `symmetry.enabled`, `symmetry.point_group`, `symmetry.subgroup` | Boolean true; optional group string, subgroup name or object with `symmetry.subgroup.generators`. With false omit the rest. See [symmetry](symmetry.md). |
| `symmetry.occupations` | Optional whole-copy array with `species`, `alpha`, `beta`; otherwise automatic. |
| `numerics.scalar_type`, `numerics.precision_bits`, `numerics.threads` | Required real type string `binary32`, `binary64`, `binary128` or `mpfr` as built. MPFR only: integer 256–65536 bits, default 256. Thread count integer, default 1, subject to backend support. |
| `numerics.thresholds.overlap_eigenvalue`, `numerics.thresholds.energy_change`, `numerics.thresholds.orbital_gradient`, `numerics.thresholds.symmetry_distance` | Positive finite reals, [SCF defaults](mahoqc-scf.md#input), respectively dimensionless, hartree, hartree and bohr. |
| `output.directory`, `output.prefix`, `output.inline_limit` | Existing directory string (`.`), plain filename string (input stem; supply on stdin), nonnegative integer (1024). |

A restart is only a guess. CI always runs HF again. Replay by saving `input`
with decimal tokens intact in the input directory and keeping the archived
starting coefficients under `output.directory`; no original SCF file is then
needed. The CI result itself is **not** a restart file. Use the
[SCF archive contract](mahoqc-scf.md#restart-archive) without editing:

| Archive path | Members |
| --- | --- |
| `method.guess` archive (`method.guess.record`) | `method`, `symmetry`, `atoms`, `n_alpha`, `n_beta`, `scalar_type`, `basis`, `inline_shells`, `orbitals` |
| `atoms` | `atomic_number`, `position` |
| `position` | Inline `unit`, `shape`, `values`, optional `complex`; not `file`, `element_type`, `precision_bits`, `byte_order`, `symmetry`, `sha256` |
| `orbitals.<spin>` | `occupations`, `coefficients` (spatial for restricted references) |
| `coefficients` | `unit`, `shape`, `file`, `element_type`, `precision_bits`, `complex`, `byte_order`, `symmetry`, `sha256` as applicable; no inline `values` |
| Archived `results.symmetry` | `enabled` only if off; otherwise also `detected_group`, `requested_group`, `higher_symmetry_unresolved`, `geometry_used`, `center`, `axes`, `symmetrized_geometry`, `displacements`, `max_displacement`, `working_group`, `working_axes`, `selection`, `species`, `blocks`, `occupations`, `descent`, `constrained`, `detected`, `working` as applicable |

## Spin-selected configuration interaction

### Details

The calculation fixes the spin projection and selects by **total spin**.
Different projections of a multiplet are not separate roots. CASCI and FCI
include all allowed occupations in their respective active sets. Every
internal closed or virtual cut must keep whole levels with a resolved gap.

For CIS and CISD the excitation level is the larger of the number of holes
in the active closed class and the number of electrons in the virtual class.
Keep **all** arrangements in each admitted sector. CISD keeps levels 0–2.
CIS keeps level 1 at the reference spin and levels 0 and 1 at other spins:
it excludes the reference multiplet, not other spins at level 0. For RHF
these are ordinary CIS and CISD. For ROHF the output says, respectively:

- The class-sector space contains the determinant ROHF CIS space and further determinants; see the manual.
- The class-sector space contains the determinant ROHF CISD space and further determinants; see the manual.

These spin-complete spaces are not replacement-rank truncations. Even CIS
allows recoupling of open spins. With two or more open orbitals it also
admits rearrangements among open orbitals beyond the configuration-level
spin completion of singles. It contains and exceeds the restricted open-shell
CIS of Maurice and Head-Gordon; do not identify the two excitation spectra.

### Derivation

See the [design](../design/ci.md#executable-contract), inactive folding and
active Hamiltonian [CI-EQ-002](../formulation/ci/ci.md#ci-eq-002) and
[CI-EQ-003](../formulation/ci/ci.md#ci-eq-003), spaces
[CI-EQ-004](../formulation/ci/ci.md#ci-eq-004) and comparison
[CI-EQ-110](../derivations/ci/ci.md#ci-eq-110), spin counts
[SPN-EQ-002](../formulation/ci/ci.md#spn-eq-002), root selection
[CI-EQ-005](../formulation/ci/ci.md#ci-eq-005), joint resolution
[CI-EQ-006](../formulation/ci/ci.md#ci-eq-006), preconditioning
[DAV-EQ-103](../derivations/ci/ci.md#dav-eq-103), and angular values and
acceptance [CI-EQ-011](../formulation/ci/ci.md#ci-eq-011)–[CI-EQ-013](../formulation/ci/ci.md#ci-eq-013)
from [CI-EQ-117](../derivations/ci/ci.md#ci-eq-117).

### Basis

[Helgaker, Jørgensen and Olsen (2000)](../references/bibliography.md#helgaker-jorgensen-olsen-mest), DOI `10.1002/9781119019572`;
[Roos, Taylor and Siegbahn (1980)](../references/bibliography.md#roos-taylor-siegbahn-1980), DOI `10.1016/0301-0104(80)80045-0` (active space only, no orbital optimization);
[Knowles and Handy (1984)](../references/bibliography.md#knowles-handy-1984), DOI `10.1016/0009-2614(84)85513-X`;
[Knowles and Handy (1989)](../references/bibliography.md#knowles-1989), DOI `10.1016/0010-4655(89)90033-7`;
[Olsen et al. (1988)](../references/bibliography.md#olsen-1988), DOI `10.1063/1.455063`;
[Davidson (1975)](../references/bibliography.md#davidson-1975), DOI `10.1016/0021-9991(75)90065-0`;
for comparison [Maurice and Head-Gordon (1995)](../references/bibliography.md#maurice-head-gordon-1995), DOI `10.1002/qua.560560840`.
See the [verification record](../verification/ci.md).

<a id="reduced-density-matrices"></a>
## Reduced density matrices

### Details

`ci.density` computes the reduced density matrices of every returned root, checks
them and reports quantities derived from them. Files are written only on request.
An empty object computes orders 1 and 2 and writes no density file; the files of
`ci.write_integrals` and of the SCF options do not depend on it. Without the object
nothing in the output changes; only the [memory limit](#memory) of MPFR runs is stricter than in M7.

```json
"ci":{"method":"fci","density":{"write":[1,2]}}
```

**What the elements mean.** $\Gamma^{PQ}_{RS}=\langle a_P^{\dagger}a_Q^{\dagger}a_Sa_R\rangle$: the
upper, first indices are the creators. There is no factor $1/k!$, so the trace of a
spin block counts ordered electron tuples divided by the permutations of equal spins
($N_\alpha$ and $N_\beta$ at order 1; $\binom{N_\alpha}{2}$, $N_\alpha N_\beta$, $\binom{N_\beta}{2}$
at order 2). The matrices belong to the CI vector as it is; they are not divided by
its norm. Orbitals are numbered as in `results.ci.orbitals.active`, from zero.

**Active orbitals only.** Inactive (frozen) orbitals are not in the matrices. For the
order 1 add an occupation of one for each inactive orbital and spin; for the order 2 use
the products in [RDM-EQ-015](../formulation/rdm/rdm.md#rdm-eq-015). `energy` includes the
inactive orbitals and the nuclei through `core_energy`.

**Output**, in `results.ci.density`:

| Member | Interpretation |
| --- | --- |
| `max_order`, `electrons` | Orders computed; active electrons `alpha`, `beta`. |
| `roots[].root` | Position in `results.ci.roots`, from zero. |
| `roots[].cluster_size` | Number of returned roots of the same label whose energies are linked by gaps of at most the `cluster` width of the solver. Above one, the matrices belong to one arbitrary vector of a nearly degenerate set. **One does not prove separation**: roots that were not requested, other spins and other labels are not seen. |
| `roots[].natural_occupations` | For each `label` (with `code`) that has active orbitals, the eigenvalues `occupations` of the spin-summed order 1, decreasing ([RDM-EQ-016](../formulation/rdm/rdm.md#rdm-eq-016)). |
| `roots[].traces` | `order`, `k_alpha` (alpha indices of the spin block), `value` and the `exact` integer ([RDM-EQ-006](../formulation/rdm/rdm.md#rdm-eq-006)). |
| `roots[].contraction_defects` | Largest difference between the partial trace of `order` and the matrix below it, for the `removed_spin` `alpha`, `beta` or `summed` ([RDM-EQ-007](../formulation/rdm/rdm.md#rdm-eq-007)). |
| `roots[].energy`, `energy_defect` | Energy from orders 1 and 2 ([RDM-EQ-010](../formulation/rdm/rdm.md#rdm-eq-010)) and its difference from the energy of the root, hartree. |
| `roots[].spin_squared`, `spin_squared_summed` | Total spin from the spin blocks and from the spin-summed matrix ([RDM-EQ-011](../formulation/rdm/rdm.md#rdm-eq-011)). |
| `roots[].lowest_eigenvalues` | Smallest eigenvalue over all blocks of `one_particle` ($\gamma$), `one_hole` ($1-\gamma$), `p`, `q`, `g` and, with `three_index`, `t1`, `t2`, `t2_prime` ([RDM-EQ-017](../formulation/rdm/rdm.md#rdm-eq-017)–[RDM-EQ-022](../formulation/rdm/rdm.md#rdm-eq-022)). Small negative values are rounding and are not set to zero; null where no block exists. |
| `roots[].checks` | One record for each check and block, [below](#density-checks). |
| `roots[].side_cars` | Descriptions of the files, by quantity name. |
| `transitions[]` | With `transitions`: `bra` < `ket` (root numbers), `trace` and `frobenius_norm` for `alpha` and `beta`, `overlap`, `checks`, and the description `side_car` of $\langle\mathrm{bra}\vert a_p^{\dagger}a_q\vert\mathrm{ket}\rangle$. All pairs, also of different labels; empty for one root. The common sign of a matrix has no meaning. |

At `max_order` 1 `energy`, `energy_defect`, both spins and `p`, `q`, `g` are null. `t1`, `t2` and `t2_prime` are
members only with `three_index`, which needs order 2. A condition that was computed is null if it has no block; its
record in `checks` tells the two cases apart (`not_requested`, `empty_spectrum`).

**What the conditions say.** $\gamma$, $1-\gamma$, P, Q, G, T1, T2 and T2' are positive
semidefinite for every state of electrons. They are **necessary and not sufficient**: a matrix that
passes need not come from a state. Here the state is known, so they test the arithmetic
and the assembly of the matrices. P is the weakest evidence, because the program builds
the order 2 as a product of a matrix with its adjoint, which is positive
even if the matrix is wrong.

<a id="density-checks"></a>
**Checks.** Each record has `check`, `block`, `status`, `value`, `limit` and `reason`. Values are dimensionless but for
`energy`, in hartree:

| `check` | Members of `block` | `value` |
| --- | --- | --- |
| `structural_zero` | `order`; null for a pair | Zero: the elements that must vanish were compared with zero |
| `trace` | `order`, `k_alpha` | Absolute difference from the exact trace, divided by the exact trace; the trace itself if the exact one is zero |
| `contraction` | `order`, `removed_spin` | Largest absolute difference |
| `spin` | `form` (`spin_blocks`, `spin_summed`) | Absolute difference of $\langle\hat S^2\rangle$ of the matrices from the value of the root |
| `energy` | null | Absolute difference from the energy of the root |
| `one_particle`, `one_hole`, `p`, `q`, `g`, `t1`, `t2`, `t2_prime` | `removed_alpha`, `removed_beta`, `label` | Lowest eigenvalue of the block. The counts are electrons removed by the operators of a row, negative if added. One more record with a null block has the lowest of all blocks |
| `transition_trace` (pairs) | `spin` | Absolute difference from the electrons of the spin times `overlap`; the trace itself without electrons |

A null `block` is thus a summary only for the eight conditions; for `energy`, for `structural_zero` of a pair and for
`not_applicable` it means that there is no block to name.

| `status` | Meaning |
| --- | --- |
| `passed` | A difference is not above `limit`. The lowest eigenvalue of a block is not below minus `limit`; it has no upper bound. The record with a null `block` summarizes a condition over all blocks: it has their lowest value and a null `limit`. For `structural_zero`, every element that must vanish by symmetry or electron count is exactly zero. |
| `not_decisive` | **The value was computed but not verified** (`reason` `rounding_not_separated`): in this scalar type and size, rounding cannot be told from an error, or the size was never measured. In **binary32** this always holds for `energy`, `spin` and `transition_trace` where they are applied; the exact zero of a spin without electrons is still checked. One warning names the checks; the exit status is 0 and the files are written. A higher precision may decide them, but not at every size. |
| `not_applicable` | Not requested (`not_requested`) or without any block (`empty_spectrum`). |

A decisive check outside its limit is an error, so no `failed` state exists. A value that must be exactly zero (`structural_zero`, a
trace without enough electrons) has the limit 0 in every scalar type and is an error if it is not zero. The other limits are calibrated and are not input. Those
applied are listed in `thresholds` as `rdm_trace`, `rdm_transition_trace`, `rdm_contraction`,
`rdm_spin`, `rdm_energy` and `rdm_eigenvalue`, arrays with `root` or `bra` and `ket`, the members of the block and the `limit`; entries of
`rdm_eigenvalue` also have the name `check`. Limits of exact zeros are not listed, so an empty array means only that no rounding limit was
applied. The checks judge rounding, not the convergence of the root; for that see its `residual`.

<a id="density-files"></a>
**Files.** Always [side-cars](outputs.md), dimensionless; `r` and `t` are root numbers:

| Quantity | Shape | Content |
| --- | --- | --- |
| `ci_rdm<k>_root<r>`, for each `k` in `write` | `[L]` | All spin blocks of order `k`, packed |
| `ci_rdm1_sum_root<r>`, with order 1 | `[n, n]` | $\bar\gamma^{p}_{q}$ at `[p, q]` |
| `ci_rdm2_sum_root<r>`, with order 2 | `[n, n, n, n]` | $\bar\Gamma^{pq}_{rs}$ at `[p, q, r, s]` ([RDM-EQ-008](../formulation/rdm/rdm.md#rdm-eq-008)) |
| `ci_trdm1_root<r>_root<t>`, for each pair | `[n, n, 2]` | Transition matrix at `[p, q, spin]`, alpha first |

The spin-summed order 2 pairs the first upper with the first lower index, so the energy is
$E_{\mathrm{core}}+\sum F_{pq}\bar\gamma^{p}_{q}+\frac12\sum(pq\vert rs)\bar\Gamma^{pr}_{qs}$ with the
arrays of `write_integrals`.

**Reading a packed file.** Its `symmetry` is `rdm_spin_blocks` and `packing` gives `order` and
`orbitals`; the [format](../design/side-car-format.md#rdm-spin-blocks) defines the order. Blocks follow for
0, 1, ..., `k` alpha indices. A tuple of increasing alpha orbitals $a$ and beta orbitals $b$ has the number
$i=\mathrm{pos}(a)+\binom nm\,\mathrm{pos}(b)$ with $\mathrm{pos}(t)=\sum_j\binom{t_j}{j}$, and the element with
creation tuple $i\le$ annihilation tuple $j$ has the number $i+j(j+1)/2$ in its block. This Python 3 function reads
one element of a binary64 file:

```python
import struct
from math import comb

def element(name, n, k, upper, lower):
    """upper, lower: (alpha orbitals, beta orbitals), each increasing."""
    pos = lambda t: sum(comb(p, j + 1) for j, p in enumerate(t))
    size = lambda m: comb(n, m) * comb(n, k - m)
    m = len(upper[0])
    if m != len(lower[0]):
        return 0.0
    i, j = sorted(pos(a) + comb(n, m) * pos(b) for a, b in (upper, lower))
    start = sum(size(h) * (size(h) + 1) // 2 for h in range(m))
    with open(name, "rb") as file:
        file.seek(8 * (start + i + j * (j + 1) // 2))
        return struct.unpack("<d", file.read(8))[0]
```

**Worked element.** H₂ at 1.4 bohr, STO-3G, full CI, binary64, `"write":[1,2]`, `output.prefix` `h2`: $n=2$ and
the root has the coefficients 0.9936272967032086 (`20`) and −0.11271555015291357 (`02`). The order 2 has
blocks of 1, 4 and 1 tuples, hence $1+10+1=12$ numbers. The element that creates the pair in orbital 0 and
annihilates it in orbital 1 is `element("h2.ci_rdm2_root0.bin", 2, 2, ((0,), (0,)), ((1,), (1,)))`:
tuples 0 and 3 of the middle block, number $1+0+3\cdot4/2=7$ of the file. The value is
−0.11199724739485444, the product of the two coefficients. In the spin-summed file `[0, 0, 1, 1]` is
−0.22399449478970887, from the two spin orders. The natural occupations are 1.9745904095074522
and 0.02540959049254795.

**Publication.** All files are first written under temporary names; final names appear only after every root and
pair has passed. A failure before that leaves no file and keeps earlier files of the same names. Renaming is safe **for each
file, not for the set**: if a rename fails, the earlier ones stay. Order: roots by number and order, packed before
spin-summed, then pairs, then the integral files, the copy of the guess of a restart and the HF files ([all programs](outputs.md#publication-order)). Use a file only with an output document of `status` `success` and
check its `sha256`.

<a id="density-cost"></a>
**Cost.** The length `L` of a packed file grows as $n^{2k}$. In binary64:

| Active orbitals | Order 1 | Order 2 | Order 3 | Order 4 |
| --- | --- | --- | --- | --- |
| 4 | 20 | 178 | 620 | 940 |
| 6 | 42 | 906 | 8 610 | 40 185 (0.31 MiB) |
| 8 | 72 | 2 892 | 53 592 (0.41 MiB) | 513 842 (3.9 MiB) |
| 10 | 110 | 7 120 | 217 470 (1.7 MiB) | 3 536 835 (27 MiB) |
| 12 | 156 | 14 862 | 676 676 (5.2 MiB) | 16 707 306 (127 MiB) |

One observation, not a benchmark: water in 6-31G at one geometry, CASCI with 8 electrons in 10 orbitals (11 148 determinants of the
label), one root in binary64 with one thread on a shared host, took 2.0 s without densities, 2.0 s with the defaults or with
`max_order` 3, 2.6 s with `max_order` 4, and 2.8 s with `three_index`. Binary128 and MPFR are much slower.

### Derivation

Definition [NOT-EQ-011](../formulation/notation.md#not-eq-011), construction
[RDM-EQ-004](../formulation/rdm/rdm.md#rdm-eq-004), selection rules
[RDM-EQ-002](../formulation/rdm/rdm.md#rdm-eq-002) and [RDM-EQ-005](../formulation/rdm/rdm.md#rdm-eq-005), traces and
contractions [RDM-EQ-006](../formulation/rdm/rdm.md#rdm-eq-006) and [RDM-EQ-007](../formulation/rdm/rdm.md#rdm-eq-007), spin
sums [RDM-EQ-008](../formulation/rdm/rdm.md#rdm-eq-008), energy and spin [RDM-EQ-010](../formulation/rdm/rdm.md#rdm-eq-010) and
[RDM-EQ-011](../formulation/rdm/rdm.md#rdm-eq-011), natural occupations [RDM-EQ-016](../formulation/rdm/rdm.md#rdm-eq-016),
conditions [RDM-EQ-017](../formulation/rdm/rdm.md#rdm-eq-017)–[RDM-EQ-022](../formulation/rdm/rdm.md#rdm-eq-022), sensitivity to
the error of a root [RDM-EQ-023](../formulation/rdm/rdm.md#rdm-eq-023), packed index
[RDM-EQ-024](../formulation/rdm/rdm.md#rdm-eq-024); [derivation](../derivations/rdm/rdm.md) and [design](../design/rdm.md).

### Basis

[Helgaker, Jørgensen and Olsen (2000)](../references/bibliography.md#helgaker-jorgensen-olsen-mest), DOI `10.1002/9781119019572`;
[Coleman (1963)](../references/bibliography.md#coleman-1963), DOI `10.1103/RevModPhys.35.668`;
[Garrod and Percus (1964)](../references/bibliography.md#garrod-percus-1964), DOI `10.1063/1.1704098` (Q and G);
[Erdahl (1978)](../references/bibliography.md#erdahl-1978), DOI `10.1002/qua.560130603`, and
[Zhao et al. (2004)](../references/bibliography.md#zhao-2004), DOI `10.1063/1.1636721` (T1 and T2);
[Nakata et al. (2001)](../references/bibliography.md#nakata-2001), DOI `10.1063/1.1360199` (P, Q and G);
[Nakata et al. (2008)](../references/bibliography.md#nakata-2008), DOI `10.1063/1.2911696` (T2').
See the verification records of the [executable](../verification/rdm.md#record-part-e), and of the
[regression cases and the external comparison](../verification/rdm.md#record-part-f).

<a id="output"></a>
## Output

Version 3 retains the [HF output](mahoqc-scf.md#output). In `results.ci`,
energies, shifts, widths and residuals are quantities in hartree. Indices
are zero based. Read the following members:

| Member | Interpretation |
| --- | --- |
| `method`, `multiplicity`, `twice_ms` | CI model and selected spin controls. |
| `space` | `levels` as above, `reference_multiplet_excluded` true only for CIS, `equals_determinant_truncation` true for RHF and false for ROHF truncations, `note` as above or null. Levels and equivalence are null for CASCI/FCI. |
| `blocking` | `parent` final HF group, `group` largest commuting sign subgroup, `generators` parent operation indices (frame signs for continuous groups), `labels` catalogue with `label`, XOR `code` and generator `characters` (minus sign sets the corresponding bit). |
| `orbitals` | `inactive` source IDs, `secondary` count, `active_electrons`, and `active` in closed, open, virtual order. Each has source slot `id`, `class`, blocking `label`, `level` index and orbital `energy`. Rotations within a level can change the orbital at a slot. |
| `core_energy`, `reference_energy` | Nuclear plus inactive contribution; HF total. |
| `blocks` | Per requested `label`: `determinants`, spatial `configurations`, `spin_states`, returned `roots` count and underlying `alpha_strings`, `beta_strings` counts before block filtering. |
| `solver` | Per solved `label`: `kind`, `iterations`, Hamiltonian `applications`, `largest_subspace`, `shift` and local `cluster` width. The `shift` is the lowest spin-averaged diagonal element of the block; both solvers subtract it while they work and add it back to the energies, so that residuals are not limited by rounding of the total energy ([design](../design/ci.md#dense-shift)). |
| `angular_route` | Null or `operator`, `axes` in the parent frame, generator scale `omega` and largest check `defect` (dimensionless). |
| `roots` | Catalogue order, increasing energy within each label. Each has blocking `label`, total `energy`, `relative_energy` from HF (not from the CI ground state), dimensionless `spin_squared` expectation, assigned `spin`, `residual` norm, `full_group_label`, `angular_momentum`, and `leading`. The energy of a dense root is fitted to the same computed image as its `residual`, so the norm does not show rounding along the vector; in binary32 the energy can be off by more than the residual ([measurements](../verification/ci.md#dense-backend-fix)). |
| `roots[].leading` | Largest absolute coefficients first. Each signed `coefficient` accompanies `occupation` in active order: `2` doubly occupied, `a` alpha, `b` beta, `0` empty. Largest magnitude positive, lowest index breaks ties. Degenerate vectors need not be unique. |

`thresholds` adds `ci_residual`, `ci_energy_change`, maximum local `ci_cluster`,
orbital `ci_resolution` and cut `ci_gap` (hartree), `ci_metric`, `ci_spin_squared`,
`ci_angular` and `ci_generator` (dimensionless; last two null without the route).
See [threshold definitions](../design/ci.md#thresholds).

Only with `write_integrals` does `results.ci_integrals` appear: `one_body`
(inactive Fock, square) and `two_body` (chemist order, rank four), all axes
active, first index fastest, unpacked in hartree. These are always
[side-cars](outputs.md) with quantity names `ci_one_body` and `ci_two_body`.
No CI vectors are written. Correlated densities are in [`results.ci.density`](#reduced-density-matrices), only on request.

### Reading labels

`full_group_label` refers to the **working** parent, not necessarily the
detected group. With symmetry off or equal groups it is the blocking label.
For other finite parents request `all`. A cluster gets a name only if every
block is exhausted (including empty blocks) or has evidence excluding missing
members beyond the cluster width, and exactly one parent species and no sum
of species restricts to the observed labels. Dense can use the first omitted
matching energy; capped Davidson has only the last returned energy. Unknown
coverage, ambiguity or insufficient scope gives null, not a guessed name.
Most degenerate patterns, including cubic E and T, remain unresolved.

`angular_momentum` is null except for final C∞v, D∞h and O(3). On these
routes even one requested label suffices. A requested finite subgroup,
symmetry off or descent on partial filling loses this route. A ²Π radical
can split the π pair on filling, as can an atom with a partially filled p
shell. Where appropriate use a whole-multiplet reference such as high-spin
ROHF with all three p orbitals singly occupied, then select the desired CI spin.

- `operator: lambda_squared`: `value` estimates the squared axial quantum
  number. `quantum_number` gives its nonnegative integer root. Names are
  `sigma`, `pi`, `delta`, `phi`, then `m4`, `m5`, etc.; D∞h adds `_g` or
  `_u`. Sigma adds the mirror sign last, for example `sigma_u+`.
- `operator: l_squared`: `value` estimates $\mathcal L(\mathcal L+1)$;
  `quantum_number` gives $\mathcal L$. Names `S`, `P`, `D`, `F`, `G`, `H`,
  `I`, `K`, then `L8`, etc. always carry parity, for example `S_u`.

Values are in atomic units of squared angular momentum. They survive a cut
nonsingleton cluster, insufficient integer resolution or failed angular
eigenvector residual test; both number and name then become null. Spin is
separate. Increasing `roots` can complete a cut cluster.

<a id="memory"></a>
## Memory

The additional payload limit covers transformation buffers, simultaneous
unique and dense integrals at expansion, retained one- and two-electron
arrays, strings, replacement tables including angular images, solver vectors
and products, dense matrix or Davidson subspace, returned columns, energies
and residuals, and angular work vectors. Dense work includes determinant-length
energies, ranking indices, work and spin image. Angular resolution retains
results but reuses the solver scratch allowance (clarified in implementation (M7 part F)). Equal spin spaces share tables. MPFR includes significands,
each with one word more than its limbs. Up to M7 that word was missing, and in the plan of the integral transformation until
2026-12-24, so an MPFR run that needed nearly all of `ci.memory_mib` can now be refused, with or without
`ci.density`; raise the limit. A run that is not refused may transform the integrals in narrower batches or in the same ones;
if it succeeds before and after the correction in the same numerical context, the computed integrals and energies are the same, bit for bit. Binary types are charged as before.
With `ci.density` the limit also covers the matrices of one root with the work arrays, eigenvalue workspace and file
buffer, and with `transitions` the vectors of all roots and the matrices of one pair. A size known before the HF calculation is refused before
it, the rest before the first root is solved. A charge equal to the limit is accepted.
It is not an RSS limit: HF/AO storage, orbital preparation, metadata, small
work arrays, cluster and backend scratch, allocator overhead and JSON are
not bounded. No disk fallback. Reduce the active space or use Davidson if
the dense matrix is the limiting allocation.

<a id="warnings-and-errors"></a>
## Warnings and errors

[SCF warnings and errors](mahoqc-scf.md) apply. No extra warning for a null
label or a short `all` block. One extra warning lists the density checks that are [`not_decisive`](#density-checks). Exit 0 on success, 1 on error, no partial
`results`. A refused element of `ci.density.write` is located
at its position, for example `ci.density.write[1]`. Bad keys, types, parity, projections, cuts, labels, root requests
or excess payload are `invalid_input` at the relevant key. Split or unresolved
cuts point to `ci.frozen_core`, `ci.active_electrons` or `ci.active_orbitals`.
UHF and unavailable or complex types are `unsupported` at `method.name` or
`numerics.scalar_type`; unrepresentable counts are `unsupported` without a
location. Iteration exhaustion is `not_converged`. Loose HF convergence can
still fail the stricter reference check. Reference, adaptation, generator,
spin, energy residual, stagnation, angular character inconsistency or arithmetic
failures are `numerical_failure`, as is a decisive [density check](#density-checks) outside its limit; its message names
the root or pair, the check, the block, the value and the limit. Impossible mappings are `internal_error`.
`metric defect`: the orbitals miss the limit `ci_metric` of a [nearly dependent basis](mahoqc-scf.md#nearly-dependent-bases), where the
remedies are. `the overlap spectrum gives no metric limit in this scalar type`: the same, beyond any test. `nonfinite MO defect`: the defect is not a finite number.
Recognized complex names are `complex`, `complex64`, `complex128`,
`complex_binary32`, `complex_binary64`, `complex_binary128` and `complex_mpfr`;
unknown names are `invalid_input` at `numerics.scalar_type`. A CI contraction
range failure reports the slot, column and AO when the running sum is not
finite. Try a wider scalar type. A nonzero product that rounds to zero counts
as zero, without a message (before 2026-12-27 it was refused). For ordinary
molecules this changes the energies by much less than their last digit
([bound and its conditions](../design/mp2.md#lost-products)), but an integral or
a splitting that is itself tiny can come out as zero.
See [common failures](outputs.md) for file errors.
