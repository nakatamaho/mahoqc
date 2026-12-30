# Reduced density matrices

Status: M8, accepted by the owner on 2026-12-23. Part A is
implemented, reviewed and corrected ([record](../verification/rdm.md#record-part-a)).
Part B is implemented, reviewed and judged on 2026-12-23 ([record](../verification/rdm.md#record-part-b)).
Part C is implemented, reviewed and judged on 2026-12-23 ([record](../verification/rdm.md#record-part-c)).
Part D is implemented, reviewed and judged on 2026-12-24 ([record](../verification/rdm.md#record-part-d)).
Part E is implemented, reviewed and judged on 2026-12-24 ([record](../verification/rdm.md#record-part-e), [corrections](../verification/rdm.md#record-part-e-fixes)).
Part F (regressions, samples, external comparison, second reading of the sources) is reviewed and judged on 2026-12-24 ([record](../verification/rdm.md#record-part-f),
[corrections](../verification/rdm.md#record-part-f-fixes)). M8 was accepted by the owner and closed on 2026-12-24.
Mathematics is in the
[formulation](../formulation/rdm/rdm.md), scope and owner decisions in the
[notes](../notes/rdm/m8-rdm-notes.md#scope), tests in the
[verification plan](../verification/rdm.md). This document extends
[`mahoqc-ci`](ci.md#executable-contract). Without `ci.density` the output does not change, with one
exception for MPFR: a run close to `ci.memory_mib` can be refused ([memory](#memory-part-e)).

<a id="modules-and-dependencies"></a>
## Modules and dependencies

| Module | Content | Depends on |
| --- | --- | --- |
| `rdm` (new, layer 2) | Packed container, index map, partial traces, spin sum, expectation values, condition matrices, natural orbitals, checks | `core`, `linalg` |
| `ci` | Construction from CI vectors, `ci/density.hpp` | adds `rdm` |
| `mahoqc-ci` | `ci.density`, side-cars, report | adds `rdm` |

`rdm` knows no strings, molecules or point groups. Orbital labels are the integer
codes of [M7](ci.md#labels), combined by exclusive or. The module was created in part A.

M10 and M11 will fill the same container from other wave functions. It holds
Hermitian matrices with the stated spin structure only. A producer whose matrix is
not Hermitian justifies and makes a Hermitian one or uses another representation;
no triangle is dropped silently. Checks are separate calls that return measurements.
What a failure means is the policy of the caller, because a response density need
not satisfy them. The first such producer is `posthf` with the matrices of the second-order energy: [M10, part D](mp2-gradients.md#density-matrices).

<a id="data-types"></a>
## Data types and API

Signatures are indicative; names follow [`code-naming.md`](code-naming.md).

```cpp
namespace mahoqc::rdm {
struct Electrons { Index alpha, beta; };

template <class Scalar> class DensityMatrix {   // one state, Hermitian, order 1 to 4
  // order(), orbitals(), electrons(), labels()
  // block(k_alpha): packed upper triangle, RDM-EQ-024
  // element(upper, lower): any spin-orbital tuples, with permutation sign
};
template <class Scalar> class TransitionMatrix; // order 1, two full n x n blocks

// Undivided left side of RDM-EQ-007 for order 2 to 4, removed spin given or summed,
// with the integer factor of every lower block. Not a DensityMatrix.
template <class Scalar> struct PartialTrace;
PartialTrace<Scalar> partial_trace(const DensityMatrix<Scalar>&, RemovedSpin);
}
namespace mahoqc::ci {
rdm::DensityMatrix<Scalar> reduced_density(const CiSpace&, column, Index order);
rdm::TransitionMatrix<Scalar> transition_density(const CiSpace&, column,
                                                 const CiSpace&, column);
}
```

- The storage is one contiguous array in the order of
  [`RDM-EQ-024`](../formulation/rdm/rdm.md#rdm-eq-024). The block $k_{\alpha}=0$,
  all beta, comes first.
- `element` sorts both tuples, multiplies the signs and conjugates when the
  row exceeds the column. Repeated indices and unequal spin counts return zero.
- Orders with $k_{\sigma}>N_{\sigma}$ are valid zero blocks, not errors. They are
  recognized before any string count with a negative population is formed.
- The factor of a partial trace is $N_{\sigma}-k_{\sigma}$ of the **lower** block, or
  $N-k+1$ when summed over spin. It can be zero, so the library never divides.
  A check compares the partial trace with factor times the lower matrix built on its
  own. Order 1 uses the scalar trace and norm.
- Eigenvalues, occupations, state traces, norms and defects are `RealOf<Scalar>`;
  overlaps and transition traces are `Scalar`.
- Everything is templated over the scalar. Real types are instantiated; see
  [complex scalars](#complex-scalars).

<a id="clarified-part-a"></a>
Clarified in implementation (M8 part A); the public headers are
[`packed.hpp`](../../modules/rdm/include/mahoqc/rdm/packed.hpp),
[`density.hpp`](../../modules/rdm/include/mahoqc/rdm/density.hpp),
[`derived.hpp`](../../modules/rdm/include/mahoqc/rdm/derived.hpp) and
[`conditions.hpp`](../../modules/rdm/include/mahoqc/rdm/conditions.hpp):

- The factor of a partial trace can also be **negative**, where the lower block
  has more indices of the removed spin than there are electrons. Both sides are
  then zero, and the factor is reported as it is.
- The formulation writes constant terms for a normalized state. The energy, both
  forms of the spin and the condition matrices take $\langle\Psi|\Psi\rangle$ as an
  argument that multiplies them; it is one for a normalized state.
- Sizes and offsets are functions of `packed.hpp`, all checked against `Index`; a
  size out of range is an error of kind `unsupported`. They cover the matrices of
  this module; the [memory](#memory) plan itself belongs to the later parts.
- The rows of a condition block are ordered by their spin orbitals, the first
  index slowest; the border rows of T2' come last.
- Natural orbitals do not read elements between different labels.

Clarified after the review of part A:

- **Ownership.** `DensityMatrix` and `TransitionMatrix` are moved, never copied, as
  the owners of `linalg`. A move transfers everything, allocates nothing and does not
  throw. The source is then a valid matrix with zero orbitals, zero electrons, no
  labels and no elements; a density matrix keeps its order. Its blocks are empty, its
  transition trace is zero, and `element` refuses every orbital. `labels()` is a view
  like `block` and `values` and is not available for a temporary.
- **Positions.** `tuple_position`, `canonical_position` and `packed_position` are for
  the producers of parts B and C. A column of $X$ there belongs to one set $A$ disjoint
  from $K_{\alpha}$ and one $B$. The producer ranks the orbitals of each spin with
  `tuple_position`, combines the ranks with alpha fastest into the global column
  (`canonical_position`), and scatters the upper triangle of each product tile to
  `packed_position`. These functions check their arguments and sizes. `element`
  evaluates the same formula from tables made by the constructor, which has
  checked the sizes; a test compares both with an independent enumeration.
- **Arguments.** An order or a negative count is refused before any arithmetic with it,
  also where no block would be visited. `spin_squared_summed` requires each electron
  count to lie between zero and the number of orbitals, as the constructors do.
  `exact_block_trace` refuses negative counts and then returns zero for an exhausted
  spin before it forms a binomial coefficient, so that the other spin cannot overflow.
- **Condition blocks.** `condition_blocks` takes labels only and is not bounded by an
  allocated matrix; its row counts are checked sums. There is no limit on the
  number of orbitals.

<a id="construction"></a>
## Construction

For spin block $(k_{\alpha},k_{\beta})$ evaluate
[`RDM-EQ-004`](../formulation/rdm/rdm.md#rdm-eq-004):

1. Take one intermediate alpha string $K_{\alpha}$ at a time, in rank order. Only
   the $\binom{n-N_{\alpha}+k_{\alpha}}{k_{\alpha}}$ sets $A$ disjoint from it give
   nonzero columns; keep only those, for all $B$.
2. Fill $X$ with rows $K_{\beta}$ from the CI vector, using the string ranks and
   the parity counts. A pair outside the CI space gives zero.
3. Form $X^{\dagger}X$ with `linalg` GEMM and add it to the packed triangle. A
   transition matrix uses two $X$ and stores full blocks.

Rows are taken in chunks of at most 1024 and product columns in tiles of at
most 256. These constants are fixed in the source, were compared once with other sizes
and frozen in part C ([times](../verification/rdm.md#tile-times)),
and **do not depend on the memory limit**. The same input therefore gives the
same numbers under every admissible `ci.memory_mib`. Columns are grouped by label
code, so forbidden products are not formed and stay exact zeros. A bra and a ket
column are compatible when bra label XOR row-tuple code equals ket label XOR
column-tuple code; equal tuple codes are not enough across labels.

| Case | Determinants | $k=2$ | $k=3$ | $k=4$ |
| --- | ---: | ---: | ---: | ---: |
| 7 orbitals, 5+5 (water, minimal basis) | 441 | 0.013 / 8.9e5 | 0.18 / 7.6e6 | 1.2 / 3.1e7 |
| 8 orbitals, 4+4 | 4 900 | 0.022 / 7.0e6 | 0.41 / 5.6e7 | 3.9 / 2.1e8 |
| 10 orbitals, 5+5 | 63 504 | 0.054 / 2.3e8 | 1.7 / 3.1e9 | 27 / 2.1e10 |
| 12 orbitals, 6+6 | 853 776 | 0.11 / 6.8e9 | 5.2 / 1.4e11 | 127 / 1.4e12 |
| 14 orbitals, 7+7 | 11 778 624 | 0.21 / 1.8e11 | 13 / 5.2e12 | 467 / 7.8e13 |

Entries are packed MiB in binary64 / multiply-adds, counted exactly for full CI
without labels and without use of the triangle. A dense spin-summed 4-RDM would
need 44 MiB, 128 MiB, 763 MiB, 3.2 GiB and 11 GiB. For order 4 arithmetic is the
limit from about 12 orbitals, earlier in software arithmetic; the manual states
this. No orbital limit is enforced.

Alternatives not taken. Without the restriction to disjoint $A$ the count for
$k=4$ is 3 to 11 times larger. Restricting $K_{\beta}$ to disjoint $B$ too would
save a further factor of 3 to 10, but turns the matrix product into scattered
updates. Recursion over products of
$\hat E_{pq}$ stores $n^{2k}$ arrays, needs lower-order corrections and passes
through states outside a truncated space.

<a id="clarified-part-b"></a>
Clarified in implementation (M8 part B); the public header is
[`density.hpp`](../../modules/ci/include/mahoqc/ci/density.hpp), the kernel
[`density_kernel.hpp`](../../modules/ci/src/density_kernel.hpp):

- The strings $K_{\beta}$ are grouped by class key and label. A chunk lies within one group.
  Only groups of the label that the columns need are visited, and groups whose virtual
  electrons, with those of $K_{\alpha}$, exceed the highest excitation level of the space are
  skipped: adding electrons never lowers that number, so their rows are zero. The number of
  closed holes of an intermediate string is **not** restricted.
- The kernel takes any order; `reduced_density` accepts orders 1 to 4 since part C, which did
  not change the kernel. Another chunk or tile size changes the rounding and hence repeats the
  calibration.
- `linalg` has GEMM for real types only. For a complex type, which only the tests
  instantiate, the kernel forms the products by a loop.
- `density_steps` gives, per spin block, the scalars of a chunk and of a tile and the
  integers of the index maps, as checked upper bounds without labels. The string tables
  of a step are counted by [`density_charge`](#memory-part-c).
- The limits of the checks are `rounding_limit` in
  [`limits.hpp`](../../modules/rdm/include/mahoqc/rdm/limits.hpp), in `rdm` because they
  depend on sizes only.

## Derived quantities

- **Partial traces, spin sum:** loops over canonical tuples of the lower order;
  each output element is computed by one owner, in fixed order.
- **Energy, spin:** [`RDM-EQ-010`](../formulation/rdm/rdm.md#rdm-eq-010) with the active
  integrals of the CI run and both forms of [`RDM-EQ-011`](../formulation/rdm/rdm.md#rdm-eq-011).
- **Natural occupations:** eigenvalues of the spin-summed 1-RDM per label,
  in decreasing order. The library returns the orbital coefficients
  $v_{pi}^{\ast}$ of [`RDM-EQ-016`](../formulation/rdm/rdm.md#rdm-eq-016), not the raw
  eigenvectors $v_{pi}$, and says so. Inactive orbitals
  have occupation two and are not listed.
- **Condition matrices:** [`RDM-EQ-017`](../formulation/rdm/rdm.md#rdm-eq-017)–[`RDM-EQ-021`](../formulation/rdm/rdm.md#rdm-eq-021),
  one dense matrix per net-spin and label block, eigenvalues only, released
  before the next. Largest dimension without labels: $2n^2$ for G,
  $n\binom n2$ for T1, $n\binom n2+n^3+n$ for T2'. That is 1460 rows (16 MiB) for
  ten orbitals, 4032 (124 MiB) for 14 and 11 820 (1.0 GiB) for 20. The T2 block is
  the leading part of the T2' block.

<a id="input"></a>
## Input

Optional object `ci.density`; unknown keys are rejected. An empty object selects
the defaults.

| Member | Type, range and default |
| --- | --- |
| `max_order` | Integer 1 to 4; default 2. All orders up to it are computed |
| `write` | Array of distinct orders in 1 to `max_order`; default empty |
| `three_index` | Boolean; default false. Report T1, T2 and T2'; needs `max_order` at least 2 |
| `transitions` | Boolean; default false. One-particle transition matrices between all pairs of returned roots |

```json
"ci":{"method":"casci","active_orbitals":6,"active_electrons":8,"roots":2,
      "density":{"max_order":3,"write":[1,2],"transitions":true}}
```

Clarified in implementation (M8 part E): a refused element of `write` is located at the element,
`ci.density.write[<i>]`; for a repeated order that is the second one. The echoed input contains all four
members with their defaults, and no `density` when it was not given.

## Output

`results.ci.density`, present only when requested. Roots are numbered from zero
in the order of `results.ci.roots`.

| Member | Contents |
| --- | --- |
| `max_order`, `electrons` | Orders computed; active electrons per spin |
| `roots` | One entry per root, see below |
| `transitions` | Only with `transitions`: one entry per pair `bra` < `ket`, also across labels: the two root numbers, `trace`, `overlap`, `frobenius_norm` per spin, `checks`, side-car description. Empty array for one root |

| Member of a root entry | Contents |
| --- | --- |
| `root`, `cluster_size` | Root number; size of its group of returned energies, see below |
| `natural_occupations` | Per label: code and occupations |
| `traces` | Per order and spin block: value and exact value |
| `contraction_defects` | Largest absolute defect of [`RDM-EQ-007`](../formulation/rdm/rdm.md#rdm-eq-007), per step and removed spin |
| `energy`, `energy_defect` | From [`RDM-EQ-010`](../formulation/rdm/rdm.md#rdm-eq-010), hartree; difference from the root; null at `max_order` 1 |
| `spin_squared`, `spin_squared_summed` | The two forms of [`RDM-EQ-011`](../formulation/rdm/rdm.md#rdm-eq-011); null at `max_order` 1 |
| `lowest_eigenvalues` | `one_particle`, `one_hole`, `p`, `q`, `g`; with `three_index` also `t1`, `t2`, `t2_prime`: raw minimum over all blocks, never clamped. Members other than the first two are null at `max_order` 1. An empty spectrum gives null, a nonempty zero matrix zero |
| `checks` | One record per check and block, [states below](#check-states) |
| `side_cars` | Descriptions of the files requested by `write` |

`cluster_size` groups the returned energies of the same label and spin whose
adjacent gaps are at most the M7 cluster width of that label (inclusive). It is not
an M7 cluster and never crosses labels. Above one, the matrices belong to one vector
of a nearly degenerate set and depend on the choice of that vector
([`RDM-EQ-023`](../formulation/rdm/rdm.md#rdm-eq-023)). A value of one does **not** prove
separation: omitted roots, other spins and partners in other labels are not seen.

<a id="output-part-e"></a>
Clarified in implementation (M8 part E). The members that the tables leave open:

| Member | Form |
| --- | --- |
| `electrons` | `{"alpha", "beta"}` |
| `natural_occupations[]` | `label`, `code`, `occupations` (decreasing); only labels with an active orbital |
| `traces[]` | `order`, `k_alpha`, `value`, `exact`, the last an integer |
| `contraction_defects[]` | `order` (the upper one), `removed_spin` (`alpha`, `beta` or `summed`), `value`; empty at `max_order` 1 |
| `spin_squared`, `spin_squared_summed` | Quantity, `dimensionless`, as the member of the same name of a CI root |
| `side_cars` | Object with the quantity as key, for example `ci_rdm1_root0`; empty without `write` |
| `transitions[]` | `bra`, `ket`; `trace` and `frobenius_norm` as `{"alpha", "beta"}`; `overlap`; `checks`; `side_car` |

`transitions: true` writes one file for each pair whatever `write` contains. The overlap of roots of different
labels is an exact zero.

<a id="side-cars"></a>
### Side-car files

Density matrices always go to side-cars, as in [M3](side-car-format.md).
`r` is the root number.

| Quantity | Shape | `symmetry` | Content |
| --- | --- | --- | --- |
| `ci_rdm<k>_root<r>` | `[L]` | `rdm_spin_blocks` | All spin blocks of order $k$ |
| `ci_rdm1_sum_root<r>` | `[n, n]` | `none` | $\bar\gamma^{p}_{q}$ at $[p,q]$ |
| `ci_rdm2_sum_root<r>` | `[n, n, n, n]` | `none` | $\bar\Gamma^{pq}_{rs}$ at $[p,q,r,s]$ |
| `ci_trdm1_root<r>_root<t>` | `[n, n, 2]` | `none` | $\gamma^{p}_{q}[\Psi^r,\Psi^t]$, last index alpha, beta |

The spin-summed file of order 1 or 2 is written with the packed one. The
layout [`rdm_spin_blocks`](side-car-format.md#rdm-spin-blocks) is the first packed
layout of the format. No CI-vector side-car is added: vectors are consumed
through the library.

<a id="publication"></a>
### Publication

1. **Stage.** Each file is written, closed and given its checksum under the temporary
   name of the [side-car rules](side-car-format.md#names-and-location) as soon as its
   matrix has passed its checks; then the matrix is released.
2. **Decide.** No final name is touched before every label is solved and every M7 and
   density check of every root and pair has passed. A failure before that removes all
   temporary files and leaves earlier files of the same names as they were.
3. **Publish.** Renames in fixed order: roots by number and order, packed before
   spin-summed; then pairs; then the M7 integral files, the copies of the guess of a restart and the SCF files as today.

From the first rename on, only the existing per-file guarantee holds: completed
renames are not rolled back, and pending temporary files are removed. Clarified in implementation (M8 part E): the files of a
root are staged together after all checks of that root, and the matrices of all its orders are released then. Staging uses
disk for output only; no intermediate of the calculation is written.

<a id="errors"></a>
## Errors

In addition to the [M7 table](ci.md#executable-contract):

| Condition | Kind and location |
| --- | --- |
| Unknown key, wrong type, order out of range, repeated or too high order in `write`, `three_index` with `max_order` 1 | `invalid_input` at the member of `ci.density` |
| Too few roots for an explicit label, no root at all | `invalid_input` at `ci.roots`, as in M7 |
| Representable payload above the limit | `invalid_input` at `ci.memory_mib` |
| Count, offset, shape or byte size beyond `Index` | `unsupported`, no location |
| Decisive check outside its limit ([owner decision 1](../notes/rdm/m8-rdm-notes.md#open-questions)) | `numerical_failure`, no location; the message names root or pair, order or block, value and limit |
| Nonfinite value, eigensolver failure, nonzero element where the structure requires an exact zero | `numerical_failure`, no location |
| Impossible mapping, quantity written twice | `internal_error` |
| Prefix, directory, write, close or rename | As in the [side-car rules](side-car-format.md#names-and-location) |

Every error gives exit status 1 and an [error document](../manual/outputs.md#error-documents), which has no member `results`
(clarified in implementation (M8 part E)).

<a id="failure-order"></a>
### Order

| Phase | Checked in this order |
| --- | --- |
| Before the SCF | M7 input, symmetry, basis and integral checks; existing `ci` controls, counts and thresholds; `ci.density`: object and unknown keys, `max_order`, `write` in array order, `three_index`, `transitions`; sizes that follow from known counts, as a lower bound of the payload |
| SCF | Deferred restart, then the solve |
| After the reference | Orbital cuts, partition, label; M7 charges for transformation, expansion and strings before each allocation; dimensions and root counts of all requested labels; all remaining sizes and [phase peaks](#memory) |
| Per label | Solve, M7 checks, then per root: matrices, checks, staging |
| After the last label | Remaining M7 label checks, transitions with checks and staging, publication |

A memory refusal needed by an earlier phase can therefore precede a root-count error.
At each step the `Index` range is checked before the comparison with the limit;
an even factor is divided out before triangular numbers are multiplied, so an
avoidable intermediate does not cause a refusal. Without `ci.density` nothing in
this order changes.

<a id="thresholds"></a>
## Checks and tolerances

The checks are identities or theorems for **any** normalized vector, so
convergence of the root does not enter; only rounding does. With
$e=2^{1-p}$, $D$ the number of determinants of the label (the larger one for a
pair), $n$ active orbitals, $N$ active electrons and $d$ the dimension of the
condition block:

| Check | Starting scale |
| --- | --- |
| Trace, relative to its exact nonzero value | $\tau_{\mathrm t}=32e\sqrt D\,n$ |
| Partial trace, absolute | $\tau_{\mathrm t}\max(1,N)$ |
| Transition trace per spin against $N_{\sigma}$ times the overlap, absolute | $\tau_{\mathrm t}\max(1,N)$ |
| Spin, both forms against the value measured by M7 | $\tau_{\mathrm t}\max(1,N^2)$ |
| Energy | $\tau_{\mathrm t}\left(\lvert E_{\mathrm{core}}\rvert+\sum\lvert F^{\mathcal I}\bar\gamma\rvert+\tfrac12\sum\lvert(pq\vert rs)\bar\Gamma\rvert\right)$ |
| Lowest eigenvalue of **each** block $\ge-\tau$ | $32e(d+\sqrt D\,n)\max(1,\lVert M\rVert_2)$ with the norm of that block |

These are starting scales, not bounds and not accepted limits. In binary32 they
become useless quickly: ten orbitals with 63 504 determinants and ten electrons give
0.96 for the spin, half of the singlet–triplet difference, and 1.9 hartree for an
assumed absolute energy sum of 200 hartree.

**Calibration rule.** Faults, regimes and margins are fixed before measuring. For
each check, scalar type and regime, record the largest clean defect with headroom
and the smallest defect of a relevant fault with margin. If they are separated,
freeze a deterministic limit strictly between them; otherwise the check is not
decisive there. Regimes that were not measured are not decisive. Orders 1 and 2 are
calibrated in part B, orders 3 and 4 in C, transitions and optional conditions in D;
a change of the kernel repeats the earlier measurements. All rules are final before
part E. The [verification plan](../verification/rdm.md#precision) records them.

Result for orders 1 and 2 (M8 part B, [measurements](../verification/rdm.md#calibration-results-b)):
the limit is the smaller of the starting scale and a cap per check. Above binary32 all checks are
decisive up to $\sqrt D\,n=12000$ and condition blocks of dimension 1152. In binary32 the
energy and the spin are never decisive. The norm of a condition block may be replaced by
a lower bound, the Frobenius norm divided by $\sqrt d$.

Result for transitions and T1, T2 and T2' (M8 part D, [measurements](../verification/rdm.md#calibration-results-d)), with the same
form of the limit. The transition trace is decisive above binary32 up to $\sqrt D\,n=12000$ and never in binary32. The three
conditions are decisive in every type up to the same size, for blocks of dimension 1460 in binary32 and binary64, 744 in
binary128 and 497 in MPFR; larger blocks were not measured. Clarified in implementation (M8 part D): `rdm_eigenvalue` therefore has two rules, one for
$1-\gamma$, P, Q and G and one for T1, T2 and T2'. The bounds of the dimension differ and do not extend each other. All rules are final.

Owner decisions of 2026-12-23, which change no limit:

1. Binary32 never decides the energy and the spin. This is accepted: they are reported as
   `not_decisive` with a warning and exit status 0. A calibration per regime is not planned.
2. The checks use the CI vector as it is given. Nothing is divided by its measured norm, so
   an error of the norm is part of the defect.
3. At order 4 the regime `R4` stays not decisive in every type. The missing fault run of full CI
   (12,6,6) ([deviation](../verification/rdm.md#calibration-gaps-c)) is not required; it may be added later.

<a id="check-states"></a>
### Check states

A record has `check`, its block (order and $k_{\alpha}$, or net spin and label),
`status`, `value` (defect or minimum), `limit` and `reason`.

<a id="check-records"></a>
Clarified in implementation (M8 part E). The members are `check`, `block`, `status`, `value`, `limit`, `reason`:

| `check` | `block` | `value` |
| --- | --- | --- |
| `structural_zero` | `order`; null for a transition | Always zero: every element forbidden by the label, [`RDM-EQ-005`](../formulation/rdm/rdm.md#rdm-eq-005), or by too few electrons of a spin, [`RDM-EQ-002`](../formulation/rdm/rdm.md#rdm-eq-002), was compared with zero. Where nothing is forbidden the record says nothing |
| `trace` | `order`, `k_alpha` | Defect relative to the exact value. Where the exact value is zero, the trace itself, limit 0 |
| `contraction` | `order` (the upper one), `removed_spin` | Largest absolute defect |
| `spin` | `form`: `spin_blocks` or `spin_summed` | Absolute difference from the spin of the root |
| `energy` | null | Absolute difference from the energy of the root |
| `one_particle`, `one_hole`, `p`, `q`, `g`, `t1`, `t2`, `t2_prime` | `removed_alpha`, `removed_beta`, `label` | Lowest eigenvalue. The row operators are those of [`RDM-EQ-017`](../formulation/rdm/rdm.md#rdm-eq-017) and the following ones; `one_particle` removes one electron, `one_hole` adds one |
| `transition_trace` | `spin` | Absolute difference from the electrons times the overlap. For a spin without electrons the trace itself, limit 0 |

- `reason` is null for `passed`; `rounding_not_separated` also covers sizes that were not measured. For `not_applicable` it is
  `not_requested` or `empty_spectrum`, and one record with a null block stands for the whole check.
- The record of a whole condition has a null `limit`, because each block has its own.
- A nonfinite value is refused before any comparison or maximum.

| Situation | `status` | `limit` | Effect |
| --- | --- | --- | --- |
| Decisive, within the limit | `passed` | number | none |
| Decisive, outside the limit | none: the error document has no `results` | in the message | `numerical_failure` |
| Clean and faulty defects not separated | `not_decisive`, reason `rounding_not_separated` | null | One warning lists the checks and suggests a higher precision; exit status 0, all values and files as usual |
| Empty spectrum or not requested | `not_applicable` | null | none |
| Zero required by the structure | `passed` by exact comparison | 0 | otherwise an error |

Whether a check is decisive follows from the rule for type and regime, **never** from
the measured value. P, Q and G are reported at order 2 or higher in every case. One more
record with a null block gives the state of the whole condition: failed if any decisive block fails, otherwise
`not_decisive` if any applicable block is, otherwise `passed`. A finite target of
zero, such as the trace between orthogonal roots, is a rounding check and not a
structural zero.

The applied limits join `thresholds` as `rdm_trace`, `rdm_transition_trace`,
`rdm_contraction`, `rdm_spin`, `rdm_energy` and `rdm_eigenvalue`, each with the
root or pair and block it applies to. None is an input. Clarified in implementation (M8 part E): each
is an array with one entry for each applied limit: `root`, or `bra` and `ket`, the members of the block, for
`rdm_eigenvalue` also `check`, and `limit`. An empty array says that no rounding limit was applied; the limit 0 of a structural
zero is not listed. Comparisons **between runs**
follow other [rules](../verification/rdm.md#precision).

<a id="memory"></a>
## Memory

Charged to `ci.memory_mib` before allocation, with the M7 payload scope (arrays, not
process size). Let $b$ be the bytes of one scalar including an MPFR significand,
$D_l$ the determinants of label $l$ and $r_l$ its returned roots:
`ci.roots` for an explicit label, the smaller of `ci.roots` and the spin-selected
dimension under `"all"`. With $R=\sum_lr_l$ there are $R(R-1)/2$ pairs.
$H_l=b\sum_{h<l}D_hr_h$ are the columns retained from earlier labels, zero without
`transitions`, and $H_{\mathrm{end}}$ those of all labels. Columns are kept by moving
them, not by a copy. The peak is the largest of

| Phase | Payload |
| --- | --- |
| M7 preparation | As in M7 |
| Solve of label $l$ | $H_l$ + M7 charge: integrals, strings, tables, solver or angular work, returned columns |
| Densities of label $l$ | $H_l$ + integrals, strings and columns still live + state peak; solver scratch is gone |
| Pairs, if any | $H_{\mathrm{end}}$ + integrals and strings still live + pair peak |

The **state peak** is the packed matrices of all orders of one root, retained
spin-summed matrices, and the largest of these buffers that are not live together:

| Step | Buffers |
| --- | --- |
| Construction | One chunk of $X$, one product tile |
| Derived quantities | Partial-trace work, spin sums under construction |
| Eigenvalues | Largest label or condition block with workspace, and a copy of T2' unless it is rebuilt, since the solver destroys it before T2 is read |
| Staging | Conversion buffers of the writer |

The **pair peak** is two full $n\times n$ blocks with two chunks of $X$ and one tile,
or with the writer buffers. Retained index maps and views count where they are
stored. Zero active electrons or orbitals of a spin are allowed and need no special
lower bound.

For $m=k_{\alpha}$ one $X$ costs $b\min(\mathrm{rows},1024)\cdot\mathrm{cols}$ with
$\mathrm{rows}=\binom n{N_{\beta}-k_{\beta}}$ and
$\mathrm{cols}=\binom{n-N_{\alpha}+m}m\binom n{k_{\beta}}$; a tile costs at most
$b\min(\mathrm{cols},256)^2$. Without chunks the largest $X$ of order 4 would be
0.034, 0.12, 0.90, 7.0 and 50 MiB in binary64 for the five cases above; with chunks
the last one is 26 MiB and the others are unchanged. Limits refuse; there is no disk
storage of intermediates and no silent change of algorithm.

<a id="memory-part-c"></a>
Clarified in implementation (M8 part C). The state peak without eigenvalues and staging, which
belong to parts D and E, is `density_charge` in
[`density.hpp`](../../modules/ci/include/mahoqc/ci/density.hpp), a function of $n$, the electrons,
the number of labels of the catalogue, the highest order and the type only:

- **Terms.** The matrices of all orders, plus the retained spin sums of orders 1 and 2, plus the larger of
  the largest construction step and the largest partial trace. The matrices include their
  labels and position tables. A step includes the string tables and index maps, which
  the table above does not name. The strings, tables and coefficients of the CI space are charged by M7
  and are not repeated.
- **Lists that grow** element by element are charged with twice their size and, while they move, three
  times.
- **Not charged.** The charge is the payload of the arrays, not a bound of the whole heap. The local scalars of the
  functions are left out: their number does not depend on the space, but in MPFR each has a significand
  on the heap, whose bytes grow with the precision.
- **MPFR.** With MPFR 4.2.2 and limbs of 64 bits, the library used here, a significand was observed to be
  allocated with one word more than its limbs: 40 bytes at 256 bits instead of 32. The interface of MPFR
  does not promise this, so another version needs a new check. The charge counts that word. The planner of
  M7 (`slot_bytes` in [`plan.hpp`](../../apps/ci/plan.hpp)) did not at the time of part C, so it charged each MPFR number one word too little.
  Owner decision of 2026-12-23: corrected in part E, not before ([now](#memory-part-e)). Since 2026-12-24 the size is defined
  once, in `core` ([size of a stored number](scalar-types.md#stored-size)); `rdm::scalar_bytes` returns it.
- **Order of the checks.** `reduced_densities` checks the arguments, then every count and byte size against the range of `Index`
  (`unsupported`), and only then compares the charge with the limit (`invalid_input` at
  `ci.memory_mib`), before any density matrix is allocated. Planning and the message of the error
  use a little memory before that. A charge equal to the limit is accepted.
- **Planner of M7.** Its functions belong to `mahoqc-ci` and count the charge of a run; the library
  cannot use them. Part E adds the state peak to them.

<a id="memory-part-d"></a>
Clarified in implementation (M8 part D). The remaining terms that depend on sizes only are functions in the same header and in
[`memory.hpp`](../../modules/rdm/include/mahoqc/rdm/memory.hpp). The phases of a run, its order of steps and the staging buffers belong to part E.

- **State peak.** `state_charge` adds the eigenvalue step to `density_charge`: the natural orbitals of the state, which stay,
  and the largest of construction, partial trace, the workspace of the natural orbitals and the condition step.
- **Condition step.** The largest block of the conditions requested: its rows, matrix, eigenvalues and the workspace that the
  LAPACK routine asks for in its query. The dimensions follow from the number of orbitals of each label. T2 is read from T2', so
  the leading part is copied before the solver destroys it; the copy is charged. Without border rows there is no copy.
- **Pair peak.** `transition_charge`: the two full blocks, two chunks of $X$, one tile and the index maps. The writer buffers are
  not in it.
- **Retained columns.** `retained_columns` gives $H_l$ for every label and $H_{\mathrm{end}}$ from the determinants and returned roots.
- **Limit.** `require_density_memory` accepts equality. The range of `Index` is checked before, for products and sums.
  The bytes of a matrix are computed before its [workspace](linear-algebra.md#symmetric-eigen-workspace) is asked for, so a
  size beyond the range is `unsupported` here and never the `internal_error` of that query.
- **Not charged.** As in part C, the local scalars; and what the LAPACK library allocates itself beyond the workspace it is given.
  MPLAPACK does so for its own temporaries. The charge is the payload of the arrays, not a ceiling of the heap. In MPFR a
  step can exceed it by some kilobytes, which were observed to grow with the precision
  ([measurements](../verification/rdm.md#mpfr-excess-d)). No allowance is charged for them, and a user of the charge must not
  promise a strict bound of the heap.

<a id="memory-part-e"></a>
Clarified in implementation (M8 part E). The plan of a run is
[`density_plan.hpp`](../../apps/ci/density_plan.hpp). It computes every size of all labels before the first comparison.

- **Before the SCF.** The lower bound is the integrals, $n^4+n^2$ scalars, plus the larger of the state peak without eigenvalues, for
  one label, and the pair peak if transitions are requested and more than one root of one label is certain. For CASCI $n$ is `active_orbitals`. The other models know only that $n$ is at least
  the larger population, which is used instead. The bound is refused at `ci.memory_mib`.
- **Densities of a label.** The columns with their energies, residuals and spins, and the index maps of its space. The
  retained columns count with the index maps of their spaces.
- **Structural zeros.** The labels of the tuples of one spin block are one more step of the state peak that is not live with the others.
- **Writer.** One buffer of at most 1 MiB and one element, reserved at once. For MPFR an element is bounded by its decimal digits and 24
  characters. It is one more step of the state peak and of the pair peak.
- **MPFR.** Owner decision of 2026-12-23: `slot_bytes` of M7 counted each MPFR number one word too little. Now `slot_bytes` is `rdm::scalar_bytes`,
  so the charge of the expanded integrals and the solver and that of the density matrices count it. The plan of
  `posthf::transform_active`, compared with the same `ci.memory_mib`, had its own size without the word in part E; corrected on
  2026-12-24 (owner decision), it uses the [same size](scalar-types.md#stored-size). An MPFR run whose
  charge was at most one word per number below the limit can therefore be refused now, also without `ci.density`. The charge of the
  binary types is unchanged.
- **Not charged.** As in parts C and D. The JSON records are not charged either. `ci.memory_mib` limits the charge, not the memory of the process.

<a id="determinism"></a>
## Determinism

Fixed loop order, one owner for every output element, constants independent of the
memory limit, one numerical context. Numerical members and side-car bytes are equal
under every sufficient limit; the output echoes the limit itself. The
[M7 sign rule](ci.md) fixes the vectors, hence also the signs of transition matrices,
except where two coefficients tie. Clarified in implementation (M8 part D): this needs the same linear
algebra library, processor kernel and number of threads. The elements of binary32 and binary64 were observed to differ in the
last bits between one and several threads of OpenBLAS, before part D as well. The sign of a transition matrix and the signs of
orbitals have no physical meaning, and comparisons must not rely on them.

<a id="complex-scalars"></a>
## Complex scalars

Not instantiated in M8 because the M7 vectors are real. Conjugation is written in
the construction, in `element`, in the natural orbitals and in the condition matrices;
the packed file layout stores the upper triangle with the row as creation tuple,
which is unambiguous for complex elements. The library tests instantiate the
container and the inner-product kernel for `std::complex<double>`.

Clarified in implementation (M8 part A): the tests instantiate the whole module
for `std::complex<double>`; the inner-product kernel follows in part B. The
eigensolver of `linalg` is real, so a Hermitian $A+\mathrm iB$ is diagonalized as
the real symmetric matrix with blocks $A,-B,B,A$, whose spectrum is that of the
Hermitian matrix with every eigenvalue twice. Its eigenvectors $(x,y)$, read as
$x+\mathrm iy$, are reduced to an orthonormal basis by Gram–Schmidt. For real scalars,
the only ones of the library, nothing is doubled.

<a id="deferred"></a>
## Deferred

State averages over degenerate roots; transition matrices of higher order;
densities including the inactive orbitals ([`RDM-EQ-015`](../formulation/rdm/rdm.md#rdm-eq-015)
gives the formula) and in the AO basis; one-electron properties; cumulants;
use of [`RDM-EQ-009`](../formulation/rdm/rdm.md#rdm-eq-009) to halve the work; label-packed
files; disk storage; threading; $\langle\hat H^2\rangle$ in the output. Semidefinite
programming is out of scope by roadmap.

<a id="manual-requirements"></a>
## Manual requirements

Written in part E with the code; the manual is not changed by this draft. The
`mahoqc-ci` page must state every member above with links to the equations; the
index order and normalization with a worked element; that matrices cover active
orbitals only and how to add the inactive ones; how to read a packed file; what
the conditions mean and that they are necessary and not sufficient; that P is
weak evidence; that `cluster_size` one does not certify separation; what
`not_decisive` means, in particular in binary32; that publication is safe per file
only; and the cost table.

<a id="implementation-parts"></a>
## Implementation parts and acceptance

| Part | Acceptance before proceeding |
| --- | --- |
| A. Module `rdm` and verifier | Index map a bijection for all orders and small $n$, including edge cases; `element` signs; partial traces with zero factors ($N=1$, $k=2$), spin sum, natural orbitals of a complex vector, expectation values and condition matrices reproduce exact verifier data; `tools/reference/rdm-oracle.py` and `tools/symbolic/verify_rdm.py` committed; dependency on `core` and `linalg` only shown by the target graph. |
| B. Orders 1 and 2 | All four models, RHF and ROHF, $\lvert\mathcal M_S\rvert\le\mathcal S$, labels on and off equal the verifier; energy and spin equal M7; checks of orders 1 and 2 calibrated for four types. |
| C. Orders 3 and 4 | Equal the verifier; $\langle\hat H'^2\rangle$; chunk and tile boundaries; refusal one byte below the charge and acceptance at it; [equal results](#determinism) under different sufficient limits; tile constants frozen; orders 3 and 4 calibrated. |
| D. Transitions, natural orbitals, conditions | Transition matrices within and between labels, with the retained columns charged; occupations; exact comparison of P, Q, G, T1, T2, T2' and their spectra; sign mutations detected; remaining checks calibrated and all rules final. |
| E. Executable | Keys, output, check states including `not_decisive`, side-cars with an independent reader, staging and publication under injected failures, errors in the stated order, replay, manual pages; byte-identical M7 outputs without `ci.density` over regressions and samples. |
| F. Exit | `regressions/M000008/`, `samples/M000008/`, PySCF comparison, second reading of the sources, provenance, whole suites in every configuration once, manual re-read and the [exit criteria](../../ROADMAP.md). |
