# G6 design: coupled cluster in `gausslet_cc`

2026-12-30, accepted by the owner on 2026-12-30; reviewed once by AI and [corrected](../notes/gausslet/g6-gausslet-cc-notes.md#review). Part A is implemented ([what it decided](#implementation-a)), [reviewed and corrected](../verification/gausslet-cc.md#part-a-review). Part B is implemented ([what it decided](#implementation-b)), [reviewed and corrected](../verification/gausslet-cc.md#part-b-review). Part C has [measured](../verification/gausslet-cc.md#part-c-results) the program on He, H2, Be and LiH and changed nothing here. It follows the [decisions of the owner](../notes/gausslet/g6-gausslet-cc-notes.md#owner-questions). AI assistance: Pi, Claude Opus 5.6; review by Pi, GPT 6.3 Astra. [Notes with the pilot](../notes/gausslet/g6-gausslet-cc-notes.md),
[formulation](../formulation/gausslet/gausslet-cc.md),
[derivations](../derivations/gausslet/gausslet-cc.md),
[verification plan](../verification/gausslet-cc.md). It uses [`cc`](cc.md) and [`gausslet_mp2`](gausslet-mp2.md) through their public headers.

<a id="module"></a>
## Modules and programs

| Place | Content | Part |
| --- | --- | --- |
| `modules/gausslet_cc/`, **layer 4**, library | CCSD of the active space by `cc`; residual in the whole basis, its step, the ratio, the singles outside. Depends on `core`, `linalg`, `cc`, `gausslet`, `gausslet_product`, `gausslet_scf`, `gausslet_mp2` | A |
| [`apps/gausslet_cc/`](../../apps/gausslet_cc/main.cpp), the program `mahoqc-gausslet-cc` | reads an output document of `mahoqc-gausslet-mp2` with its active space, and the export behind it | B |
| Tests, reference programs | dense program for small sets; CCSD of the whole basis by reflections; two electrons by own programs | A, C |

<a id="reuse"></a>
## What is taken over, and what is not changed

| Part | Use |
| --- | --- |
| `cc::solve`, `cc::solve_with_triples`, `AoBackend` | **Unchanged.** The active orbitals are the AO functions: $n=m=n_o+M_{\rm act}$, $S=1$, the one-body operator is $h^{\mathcal X}$, the tensor $(pq\vert rs)^{\mathcal X}$ unpacked. `ReferenceSpace` is a public structure of plain data; the module fills it itself: one spin, unit columns for the orbitals, $f=C^{\mathsf T}FC$ over occupied and active orbitals, levels, frozen density zero, $E_{\rm d}$, the gap limit of [M6](mp2.md#gates). `solve_with_triples` wants the public `ScfReference` around it: the same space, $h^{\mathcal X}$, both spins with these levels, all occupied orbitals active, no labels, and an empty `WorkingGroup`, as without symmetry. Its precondition speaks of the group given to `make_reference`; here none was called, and an empty group is what it would have got. The test against `make_reference` covers this use. So no small Hartree–Fock problem is solved again and the determinant stays that of G4 |
| `cc::make_reference` with `scf::solve` | in a **test** only: the second way to the same energy |
| `gausslet_mp2`: reference, virtual space, cuts, $e_k$, signs, traces | used. The step of [`remainder.hpp`](../../modules/gausslet_mp2/include/mahoqc/gausslet_mp2/remainder.hpp) is private to its class and bound to the residual of the second-order energy. `apply_step` there takes the residual as an argument already, and `traces` is public. **Part A adds a thin public entry** for a given residual and two names for sets of signs. The path of G5 keeps its order, batches and sets 0 to 2. That is a change in a module of the gausslet line, not of the main line; that the outputs of `mahoqc-gausslet-mp2` stay equal in every bit is compared, not assumed |
| [`gausslet_reference.hpp`](../../apps/common/gausslet_reference.hpp) | reader of the export and of the orbitals |

**No code of the main line changes.** Not used: another `ContractionBackend` with the two-index interaction over all sites, which the [design of `cc`](cc.md#interface-contracts) prepares. It would need coefficient matrices with $N$ rows, which is fine, but also matrices $N\times N$ for its Fock operation and for each pair of the ladder: 130 GB each for LiH.

<a id="interfaces"></a>
## Order of work

1. Read, check, plan the memory.
2. Rebuild $X_{\rm act}$, the potentials $\mathcal V(c_k\circ x_a)$, $FX$ and the first-order amplitudes in the space with the functions of G5.
3. Unpack the integrals and give up the packed ones; CCSD, on request with triples. Give up the tensor after step 4.
4. $y_i$, $\mathcal V(c_k\circ y_i)$, $\tilde FX$, $\zeta^{ij}_b$; $B^{ij}$ from the arrays of the active space.
5. $\varrho_i$; [conjugate gradients](#singles); $\Delta E_{\rm S}$.
6. For each vector $z$: samples of $b,a$ for $\mathcal Q$ and for $\mathcal R$; $\theta$ of each from its own sums over a set of vectors of its own; $\hat f$, $\sigma_f$.
7. $E_{\rm cc}$, $\sigma_{\rm cc}$, $\Lambda_{\rm cc}$.

<a id="singles"></a>
*Singles outside.* For each $i$ the equation $\Pi(F-\epsilon_i)\Pi\,d=\varrho_i$, conjugate gradients with the preconditioner $(T+s_0)^{-1}$ of G3:

- $\varrho_i$ and every preconditioned vector are projected with $\Pi$, so all directions stay in the empty space. A right-hand side that is zero gives the energy zero without an iteration.
- *End:* $\lVert r\rVert\le\eta\lVert\varrho_i\rVert$ with $\eta=\sqrt\epsilon$ of the scalar type. The energy $-2\varrho_i\cdot d$ is of second order in the remaining residual, so its error follows $\epsilon$. Then $r=\varrho_i-\Pi(F-\epsilon_i)d$ is **formed anew** and must be at most $2\eta\lVert\varrho_i\rVert$ plus the [rounding of one action](gausslet-rhf.md#rounding) of $F$ on $d$, which decides in binary32.
- *Accuracy of the energy:* what the iteration leaves is $2\sum_i\lVert r_i\rVert^2/(\epsilon_a^{\min}-\epsilon_i)$ with the lowest active level. It is no bound, because the lowest level of the whole space may be lower. Above $10^{-6}$ hartree it is a failure. The printed estimate also contains what no iteration lowers: $2\sum_i\lvert d_i\cdot r_i\rvert$, which is zero in exact arithmetic, and the roundings by their worst-case counts, each times $2\lVert d_i\rVert$: one action of $F$ on $d_i$, and $(N+8)n_o$ roundings for the projection and the product. They decide in binary32 and are only stated.
- *Failure,* always `numerical_failure` without an energy: $p\cdot\Pi(F-\epsilon_i)p\le0$ for a direction that is not zero, which means an empty level below an occupied one ([GMP-AS-001](../derivations/gausslet/gausslet-mp2.md#gmp-as-001)); a number that is not finite; the new residual too large; 500 iterations.
- *Output:* iterations and new residual for each $i$. In the pilot the energy did not need more than 25 iterations; its end criterion was another one and is not taken over.

*Signs.* Those of G5 with sets of their own (3 for $\theta$, 4 for the ratio), so that no vector is one of G5. For $\theta$ 8 vectors are fixed in the module.

<a id="implementation-a"></a>
## Clarified in implementation (part A)

[`active_solution.hpp`](../../modules/gausslet_cc/include/mahoqc/gausslet_cc/active_solution.hpp), [`whole_residual.hpp`](../../modules/gausslet_cc/include/mahoqc/gausslet_cc/whole_residual.hpp), [`singles.hpp`](../../modules/gausslet_cc/include/mahoqc/gausslet_cc/singles.hpp) and [`outside.hpp`](../../modules/gausslet_cc/include/mahoqc/gausslet_cc/outside.hpp); see the [record](../verification/gausslet-cc.md#part-a-record).

- *Entry in `gausslet_mp2`.* `Remainder::step_of(z, given)` returns $\mathcal Rz$ and $\mathcal Dz$ for a residual that the caller applies; the first step of G5 is this function with its own residual. The [signs](#singles) are the sets `ratio_length` (3) and `ratio` (4), and `random` is public. Order of operations and sets 0 to 2 stay.
- *$B^{ij}$ holds for all amplitudes.* The derivation has $B^{ij}$ as minus the sum of the dropped terms, which needs a residual of zero. `inside_part` adds the residual that `cc::residual` gives for the same amplitudes. This costs one more evaluation, takes the threshold of the solver out of $\mathcal Q$, and makes $X^{\mathsf T}\mathcal QX=0$ up to rounding for **any** amplitudes. So the check below compares the residual on the sites with that of `cc`, and its limit is rounding alone.
- *Order.* The tensor is given up after $B^{ij}$ and before the $\zeta$, so both are never in the memory together.
- *Action.* One vector after the other. All products of matrices have fixed shapes (blocks of 512 sites), so no bit depends on the number of vectors. $\tilde Fx_c$ begins with the stored $Fx_c$; the $M_{\rm act}$ actions of $h$ are saved.
- *Reference for `cc`.* Its Fock matrix is formed from the arrays; the arrays are refused if it differs from the levels by more than a quarter of the gap limit, the norm that the gap allows a residual. $\eta$, thresholds and iterations of `cc` are those of its options, which the caller sets, as `default_residual` with $m$ functions.
- *Space from a file.* `given_space` rebuilds $FX$, levels and pair integrals for vectors that are used as they are. `virtual_space` of G5 would diagonalize again and could change signs, and the integrals of the file would then not belong to the orbitals. The levels must ascend; a difference up to a quarter of the gap limit, which is also allowed beside the diagonal, can be rounding between degenerate levels. Gap and scale use the true extrema. `check_integrals` is the comparison of the [table](#checks): $h^{\mathcal X}$ and up to eight different integrals of each of the six classes, those of the first and the last functions included, against twice the count of the roundings times the integral of the absolute functions.
- *Singles.* Right-hand sides are scaled to the norm one. $s_0=\frac12$ hartree, as in the doubles. The rounding of an action of $F$ is formed from the bounds of [G2](gausslet-product.md#rounding), which copy the factors; the plan of the memory counts the copy. The right-hand side is projected twice. If at most the rounding of the projection of the given column is left, there is no iteration and no energy, and the rest counts in the estimate of the error. At most the 500 iterations can be asked for.
- *Inside.* The check applies $\mathcal Q^{ij}$ to $XX^{\mathsf T}z$ for the first vector of set 3, once as it is and once with absolute terms of the ladder; norms stand for the terms with $\zeta$, $F$ and $B$.
- *What belongs together.* `coupled_energy` forms $E^{(2)}[X_{\rm act}]$ and its amplitudes from the space that it gets, so they cannot be those of another one. The amplitudes of CCSD are tested by the check of the part inside. `solve_active` and `coupled_energy` measure that the active orbitals are orthonormal and orthogonal to the occupied ones, and shapes are compared before an array is read or allocated.
- *Kinds.* `CoupledEnergy::outside` is `computed`, `nothing` ($X$ is the whole empty space) or `left_out` (no $E^{(2)}$ of the whole basis, or no vectors). An exact $E^{(2)}$ is one with the deviation zero. The library takes 2 vectors or more; the 8 of the [key](#program) belong to the program. *Five times its own standard deviation* means that of the mean $\bar q'$.
- *Resolved.* `resolved` is false if $E^{(2)}_1-E^{(2)}[X_{\rm act}]>-3\sigma_z$. Both warnings belong to the program.
- *Bytes.* `active_bytes` and `coupled_bytes`, upper values before any allocation. The limit of `solve_active` holds for its own arrays and what `cc` plans, which gets what is left. `coupled_bytes` is for factors from an export.

<a id="cost"></a>
## Cost

Actions of $\mathcal V$, $n_\tau=11$:

| Step | Actions | LiH, $M_{\rm act}=100$ |
| --- | --- | --- |
| Integrals, in G5 already | $\frac12m(m+1)$ | 5253 |
| $\zeta$, singles | $2n_oM_{\rm act}+n_o^2M_{\rm act}+O(n_o^2)$, and some 30 iterations for each $i$ with $n_o+1$ actions | 1000 |
| One vector of the ratio | $(n_\tau+1)(n_o+M_{\rm act})+(n_\tau+1)n_o+2n_o^3$ | 1260 |
| $8+16$ vectors | | 30000 |

*Time*, from these counts and the [measured times of G3](../notes/gausslet/g3-gausslet-rhf-notes.md#sizes) for one action on one thread: one vector 0.7 minutes for He, 1.1 H2, 1.3 Be, 2.1 LiH, so 17, 26, 31 and 51 minutes for $8+16$ vectors with $M_{\rm act}=100$. With the settings of the [plan](../verification/gausslet-cc.md#long): H2 43 minutes for $8+32$ vectors, Be 46 with 150 orbitals. *Measured* in [part C](../verification/gausslet-cc.md#part-c-runs), whole runs beside other work: He 18.6, H2 41.7, Be 54.6, LiH 59.3 minutes. The module is serial, as in G5. The vectors are independent; if LiH is too slow, threads over the vectors are the first thing to add, with sums in a fixed order.

*Memory.* The unpacked tensor of `cc` has $m^4$ numbers: 0.87 GB for $m=102$, 4.3 GB for 152, 13.3 GB for 202, 33 GB for 252 in binary64, twice that in binary128. The packed array beside it has an eighth of that, 0.1, 0.5 and 1.7 GB; both exist while it is unpacked, so 200 orbitals need about 15 GB and what `cc` plans; for the measured CCSD(T) of Be and LiH without random vectors the program plans at most 14886 MiB, below its default. The rest is small: the CCSD plan for $n=100$, $o=10$ is [0.12 GB](cc.md#memory), and the step needs $M_{\rm act}$ potentials and $n_o^2M_{\rm act}$ vectors $\zeta$ of $N$ numbers, 0.5 GB for LiH.
*Time of `cc`*, four electrons, each iteration: $3m^4$ multiply–adds for the ladder and $12m^4$ for the first quarters of the [blocks](cc.md#ao-backend), the later ones on top; the pilot needed 11 s for a whole Be with 100 orbitals in NumPy. Whole runs with CCSD(T), 200 orbitals and no random vectors took 6.6 (Be) and 8.8 minutes (LiH) on one thread, with at most 14401 MiB. So the **tensor and the integrals limit the active space, not the coupled cluster**: $M_{\rm act}\le200$ is practical, 100 is what is needed, 150 for Be.

<a id="program"></a>
## Program

Input version 2 with `system`, `numerics`, `output` and the section `gausslet_cc`:

| Key | Type, default | Meaning |
| --- | --- | --- |
| `gausslet_cc.space` | string, required | output document of `mahoqc-gausslet-mp2` with an active space **and its integrals**; relative to the directory of the input, or absolute. Its files are looked for beside it. The export is found from the key `gausslet_mp2.reference` in its echoed input, relative to the directory of **that document**; a run of G5 that wrote its output into another directory needs an absolute path there. The digests decide whether it is the right file |
| `gausslet_cc.model` | `ccsd` or `ccsd(t)`; `ccsd` | triples in the active space only |
| `gausslet_cc.random_vectors`, `gausslet_cc.seed` | 16 and 1 | $n_f$, 8 to $2^{24}$; 0 leaves everything outside of the active space out, and the output says so |
| `gausslet_cc.max_iterations`, `gausslet_cc.diis_size`, `gausslet_cc.memory_mib` | as in [`mahoqc-cc`](cc.md#executable-contract); 16384 | the measured runs with 200 orbitals had 24576 set, and 6144 in `mahoqc-gausslet-mp2`; both plans are below the defaults |

*A new program and no option of an existing one:* `mahoqc-cc` starts from atoms and Gaussian functions and belongs to the main line; `mahoqc-gausslet-mp2` would have to compute its random step again for every coupled-cluster run. A frozen core is refused, because $\mathcal Q$ is derived for all electrons.

*Output:* `energy` (reference, `active_space`, `outside`, `singles_outside`, `correlation`, `total`, `kind`), `ratio` ($\hat f$, $\sigma_f$, both $\theta$, vectors, seed), `standard_deviation`, `left` ($\Lambda_{\rm cc}$), `triples` with the sentence that they belong to the active space, `solver`, `t1_diagnostic`, `not_estimated`, `memory`.

*Taken from the document of G5:* $E^{(2)}_1$, $\sigma_z$, $E^{(2)}[X_{\rm act}]$. The last one is formed again and compared. The part outside then depends on two things that must not be mixed up:

| Document of G5 | Active space | Result |
| --- | --- | --- |
| with a step | smaller than the empty space | as above |
| `kind` = `space` because its first space is the whole empty space | smaller | $E^{(2)}$ is exact there: used with $\sigma_z=0$ and no $\Lambda_1$ |
| the same | the whole empty space | $\mathcal Q=0$; no ratio, `outside` and `singles_outside` are 0, `kind` says that nothing is outside |
| no step, by zero vectors | smaller | $E_{\rm act}$ alone, and the output says so |

<a id="checks"></a>
## Checks and refusals

| Check | Consequence |
| --- | --- |
| Keys, contents of the documents, sizes, digests, molecule, memory | `invalid_input` before the first action of $\mathcal V$ |
| A document or file that cannot be read; output directory | `io_failure`, also before it |
| Active orbitals: orthonormal, orthogonal to the occupied ones; $h^{\mathcal X}$ and 8 integrals of each class formed anew | `numerical_failure` |
| CCSD does not converge | `not_converged` |
| Singles outside | [above](#singles) |
| $X^{\mathsf T}\mathcal Q^{ij}X$ applied to one vector is rounding ([part A](#implementation-a)) | `numerical_failure` |
| $b$, $a$ of the length for $\mathcal Q$ or for $\mathcal R$ not finite or not positive | `numerical_failure` |
| $\bar q'$ less than five times its own standard deviation, or $\hat f\le0$: no usable quotient | `numerical_failure` |
| $E^{(2)}_1-E^{(2)}[X_{\rm act}]>-3\sigma_z$: the remainder has the wrong sign or is lost in its noise | warning; the part outside is printed as not resolved |
| $\Lambda_{\rm cc}$ above 0.2 mEh | warning |
| $\mathcal T_1$ of [`CC-EQ-036`](../formulation/cc/cc.md#cc-eq-036) | reported, no limit |

<a id="implementation-b"></a>
## Clarified in implementation (part B)

[`apps/gausslet_cc/`](../../apps/gausslet_cc/main.cpp); see the [record](../verification/gausslet-cc.md#part-b-record). Keys, defaults, refusals and warnings of the [program](#program) are unchanged. What was open:

*Two documents.*

- *Judged in the first one:* name and version, program, `status`, scalar type with its bits, `constants_set`; active space and integrals present; `frozen` 0; `occupied` against the molecule of the input; shapes of the four files, their names, sizes and digests; the sentence in `order`, the only statement of how the integrals are packed, which both programs have from one place. $N$ comes from the shape of the orbitals.
- *The export* is the file that the first document names, and its SHA-256 must be the one in the first entry of `provenance.data_files` there. This is tested on the same bytes that are then read. The digests of its own files stand in it, so the one digest fixes all of them. Then the [reader of G5](gausslet-mp2.md#reference) reads it with all its checks, the molecule of the input included, and $N$ is compared. That reader was divided into functions for this, without another result.
- *Repeated runs.* A document contains the times of its run, so a repeated export has another digest and is refused, although its numbers are the same.
- *Location* of every refusal of a document or file: `gausslet_cc.space`, with file and place in the text, those of the molecule at their own keys.
- *Provenance:* kinds `gausslet_space` and `gausslet_space_file`, then those of G5, in the order in which they are read.

*Numbers of the files.* Tested in this order, after the determinant ([step 5](gausslet-mp2.md#reference) of G5), each with `numerical_failure` at `gausslet_cc.space`:

1. The rotation in the file is **used** and not formed anew: another library or processor could give another sign, or turn orbitals of nearly equal levels, and the integrals would not belong to them. `Reference` of [G5](gausslet-mp2.md#interfaces) tests that it is orthogonal, and that $C^{\mathsf T}FC$ is diagonal in it with ascending levels. The limit of the first is that of orthonormal vectors of [G3](gausslet-rhf.md), a pure number; that of the other two, elements beside the diagonal and order of the levels, is an energy, the larger of $2\sqrt\epsilon\max(1,\lvert\epsilon_i\rvert)$ and the norm of the residual, a quarter of the gap limit as for the active orbitals in `given_space`.
2. `given_space` and `check_integrals` of [part A](#implementation-a).
3. $E^{(2)}[X_{\rm act}]$ formed again, against the recorded one within $\nu e\,(1+\lvert E^{(2)}\rvert)$ hartree, $\nu$ the [count of the roundings](gausslet-rhf.md#rounding) of an energy and $e$ the spacing at one. It counts the worst case; the differences seen are below $0.2\,e$.

*Cases.* With a step in the first document $E^{(2)}_1$ and $\sigma_z$ are its `energy.correlation` and `step.standard_deviation`. Without one, the energy is exact if `space.kept` is $N-n_o$, and else there is no second-order energy of the whole basis. The names of `kind`: `whole_basis`; `whole_active`, the active space is the whole empty space; `active_space`, nothing outside was computed. `reason` says why, as in G5.

*Planned bytes.* Factors and exported orbitals, the space by `space_sizes` of G5, and the larger of two phases:

1. `active_bytes` and what `cc` plans, that is the larger of CCSD and the triples;
2. if a part outside is computed, the amplitudes and $B^{ij}$, counted with the matrices of `active_bytes`, and `coupled_bytes`.

`cc` has no public function for its plan, and nothing of the main line changes. So the program has the formulas of the closed shell from the [design of `cc`](cc.md#memory). `cc` gets as its limit exactly what was planned; if its own plan ever becomes larger, it refuses, and the limit of the input is not exceeded. *Not contained:* the reading of the documents.

*Output.*

- Added to the list of the [program](#program): `second_order` with the numbers that were taken over, `active_space` with the numbers of functions and the parts of the energy, `singles` with the output of the [conjugate gradients](#singles), `statement`; in `energy` `reason` and `outside_resolved`; in `ratio` the lengths, the mean lowerings and the check of the part inside.
- `energy.total` is that of CCSD, without triples; `triples.total` has them.
- `thresholds` has `reference_residual`, `level_gap`, `cc_residual` and `cc_energy_change`. The last two are the defaults of [`cc`](cc.md#default-cc-residual) with $m$ functions; there is no threshold in the input.
- `not_estimated` begins with the four names of G5. `virtual_space` follows if nothing outside was computed, `second_order_step` if a part outside rests on a step whose rest $\Lambda_1$ the first document does not have, `triples_outside` with triples of more than two electrons unless nothing is outside.
- `output.directory` is judged as in G5, although no file is written.

*Not reached by a test of the program:* the singles without a minimum and a length that is not positive. They need an empty level below an occupied one, which the step of G5 finds before, so that there is no document to begin with. The library tests cover the first.

## Scalar types

Every type on small sets. Full systems in binary64 only.
