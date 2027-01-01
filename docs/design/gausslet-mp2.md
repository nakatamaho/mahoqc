# G5 design: second-order energy in `gausslet_mp2`

2026-12-30, accepted by the owner the same day; reviewed once by AI and corrected. Part A is implemented ([what it decided](#implementation-a)), reviewed once by AI and [corrected](../verification/gausslet-mp2.md#part-a-correction). Part B is implemented ([what it decided](#implementation-b)), reviewed once by AI and [corrected](../verification/gausslet-mp2.md#part-b-correction). Part C is implemented ([what it decided](#implementation-c)), reviewed once by AI and [corrected](../verification/gausslet-mp2.md#part-c-correction). Part D changed neither module nor program; it [measured](../verification/gausslet-mp2.md#part-d-results) four systems. It follows the [nine decisions](../notes/gausslet/g5-gausslet-mp2-notes.md#owner-questions). AI assistance: Pi, Claude Opus 5.6; reviews by Pi, GPT 6.3 Astra. [Notes with the pilot](../notes/gausslet/g5-gausslet-mp2-notes.md),
[formulation](../formulation/gausslet/gausslet-mp2.md),
[derivations](../derivations/gausslet/gausslet-mp2.md),
[verification plan](../verification/gausslet-mp2.md). It uses [`gausslet_product`](gausslet-product.md), [`gausslet_scf`](gausslet-rhf.md) and the reader of the [export](gausslet-executable.md#format) and changes none of them.

<a id="module"></a>
## Modules and programs

| Place | Content | Part |
| --- | --- | --- |
| `modules/gausslet_mp2/`, **layer 4**, library, templates only | virtual space, energy in it, remainder, natural orbitals, arrays of the active space. Depends on `core`, `linalg`, `system`, `gausslet`, `gausslet_product`, `gausslet_scf`, and on `basis` for its [table of solid harmonics](../formulation/basis/gaussian-basis.md#gbs-eq-015) only; not on `integrals`, `posthf` or `cc`. Its row and its dependencies enter the [architecture](architecture.md) in part A | A, B |
| [`apps/common/gausslet_reference.hpp`](../../apps/common/gausslet_reference.hpp) | [reader of the reference](#reference), also for G6 | C |
| [`apps/gausslet_mp2/`](../../apps/gausslet_mp2/main.cpp), the program `mahoqc-gausslet-mp2` | reads an output document of `mahoqc-gausslet-scf` with its files, writes energies and the active space | C |
| `io` | the section name `gausslet_mp2` among the optional sections | C |
| Tests | whole space by [reflections](../derivations/gausslet/gausslet-mp2.md#gmp-eq-107), dense program, reference programs, complete integrals by [finer sites](../derivations/gausslet/gausslet-mp2.md#gmp-eq-108) | A, B, D |

The program takes the **export** as its input and solves no Hartree–Fock problem again. G4 has a tested reader for the operators; that of the orbitals is [new](#reference). A second preparation for LiH would cost 100 s, and two programs could then disagree on the reference.

<a id="reference"></a>
**Reading the reference** (part C). The program reads one successful output document of `mahoqc-gausslet-scf`:

1. Name and version of the output, name of the program, `status`; `method.name` `rhf`; the scalar type of this run; `results.hamiltonian` present.
2. `read_hamiltonian` of [G4](gausslet-executable.md#reader) with all its checks, unchanged. The interaction must be `present`.
3. `results.orbitals.spatial`: `coefficients` by the reader of `io` (name, size, SHA-256, finite numbers), shape $[N,n_o]$ with $N$ of the export; `fock` $[n_o,n_o]$. `results.electron_counts` must be $n_o,n_o$, and $2n_o$ the charge of the nuclei less that of the molecule.
4. `system` of the **own** input, which `io` requires in every document, must give the nuclei and positions in bohr of the export, equal in every bit, and the charge and multiplicity of its echoed input. So the input says which molecule it is, and a wrong file is refused.
5. From the rebuilt factors and the orbitals, by the functions of G3, are formed anew and compared: orthonormality ([limit of G3](gausslet-rhf.md#orthonormality)); $C^{\mathsf T}FC$ with `fock`, elements within twice the recorded `error_estimates.rounding.residual`; $\|\mathcal R\|$ at most twice the larger of the recorded `gausslet_residual` and that rounding; the total energy within the recorded `energy_allowance`. If the record withholds a rounding (null), the estimate `typical` takes its place.

Steps 1 to 4 need no action and give `invalid_input`; step 5 needs $n_o$ actions of $h$ and $n_o(n_o+1)/2$ of $\mathcal V$ and gives `numerical_failure`. *This shows* that orbitals and operators belong together and that the record is that of these orbitals. *It does not show* a proved minimum, nor the errors that G4 names as not estimated.

<a id="reuse"></a>
## What the MP2 of the main line gives

| Part of [`posthf`](mp2.md) | Here |
| --- | --- |
| `posthf::mp2` with `scf::solve` | **Fits unchanged for the active space.** With [`GMP-EQ-012`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-012) as $S=1$, $T=h^{\mathcal X}$, $V=0$ and the four-index array it computes $E^{(2)}[X_{\rm act}]$ by other code: a **test**. It solves the small Hartree–Fock problem again, as it must ([gates](mp2.md#gates)), and may [relax](../formulation/gausslet/gausslet-mp2.md#gmp-eq-012); the [plan](../verification/gausslet-mp2.md#tests) has the limit for that |
| `cc`, `ci` | the same door for G6: they take the references and AO arrays of `scf`, so the $m$ functions of the active space are their "AO basis" |
| Formula, spin components, frozen core, gap rules | taken over in definition; `alpha_alpha`, `opposite_spin` and so on mean the same |
| Transformation, blocks by symmetry, batches | do not fit: they begin with $(\mu\nu\vert\lambda\kappa)$ of all functions, $N^4$ numbers |
| Unrelaxed density | the formula [`MPG-EQ-009`](../formulation/mp2/mp2-densities.md#mpg-eq-009), but not the code, which stores blocks of spin amplitudes of an AO reference |

`gausslet_mp2` itself does not link `posthf`. So the comparison stays independent, and the module stays free of AO code.

<a id="interfaces"></a>
## Interfaces

All in `mahoqc::gausslet_mp2`, over `Real` as in G3.

| Header | Content | Part |
| --- | --- | --- |
| `reference.hpp` | `Reference`: factors, canonical occupied orbitals from $c$ and the symmetric part of $C^{\mathsf T}FC$, the rotation, their potential $\varphi=\mathcal Vn$, active range. Refuses orbitals whose residual exceeds a given limit. Since G6 also with a given rotation, which is [tested and used](gausslet-cc.md#implementation-b); the program of G5 does not use this way | A |
| `virtual_space.hpp` | functions [`GMP-EQ-010`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-010) from a list (nucleus, largest $\ell$, exponents for each $\ell$), or given vectors; projection, orthonormal set, $FX$, canonical levels | A |
| `pair_energy.hpp` | $\tau^{ij}$, pair energies S and T, $E^{(2)}[X]$; natural orbitals and choice of $X_{\rm act}$ | A |
| `remainder.hpp` | residual, step, traces, $\theta$, $E^{(2)}_1$ with $\sigma_z$, $\mathcal L$, and all samples | B |
| `active_space.hpp` | arrays [`GMP-EQ-012`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-012) | B |

*Order of work.*

1. Canonical occupied orbitals, $\varphi$.
2. Functions at the sites, $\Pi$; a function whose norm falls by the projection below the limit of dependence is dropped. Orthonormalization by the eigenvectors of the overlap matrix of the normalized functions; eigenvalues at or below $2^{10}M\epsilon$ of the scalar type are dropped and counted. A second projection and orthonormalization follow. The orthonormality is measured as in [G3](gausslet-rhf.md#orthonormality).
3. $FX$; $X^{\mathsf T}FX$ is made diagonal; gaps are tested.
4. For batches of $x_b$: $V_{jb}=\mathcal V(c_j\circ x_b)$ **once** and its products with all $c_i\circ x_a$; they also give the exchange in $FX$. $V_{jb}$ is dropped after its batch.
5. $\tau^{ij}$, energies, $D$ and occupations in the space of the given functions. *First cut*, if `space` is given: $X\leftarrow[Xv_1,\dots,Xv_M]$, with $FX$ rotated alike, made diagonal again, $\tau$ and energies formed anew from the rotated pair integrals. This is the $X$ of all following steps, and $E^{(2)}[X]$ is its energy.
6. *Second cut*, only for the active space, from the density of **this** $X$: $X_{\rm act}$, made diagonal, energy formed anew.
7. The step: $n_\theta=16$ vectors give $\theta$; $n_z$ others the mean and $\sigma_z$; $\hat n$ further ones $\mathcal L$ and $\hat\sigma$.

*Cuts.* Occupations that differ by less than $2^{10}M\epsilon n_1$ belong to one set. If the requested number divides a set, the whole set is dropped; the number kept is printed.

*Sharing.* One grid $\tau_k$ serves all pairs, so $\mathcal V(c_j\circ e_kz')$ serves all $i$. All $e_k$ are diagonal in the eigenvectors of $T^\nu$, so $z'$ is transformed once, and only one change of the basis is needed for each $k$ and each result.

<a id="cost"></a>
**Cost**, actions of $\mathcal V$:

| Step | Actions | He, $M=160$, $n_\tau=10$ | LiH, $M=250$, $n_\tau=11$ |
| --- | --- | --- | --- |
| $E^{(2)}[X]$ and $FX$, $M_0$ given functions | $n_oM_0$ | 164 | 630 |
| $\theta$, $E^{(2)}_1$: one vector | $n_o(n_\tau+1)+n_o^3$ | 12 | 32 |
| the same for $16+128$ vectors | | 1700 | 4600 |
| $\mathcal L$: one vector | $2n_on_\tau(n_\tau+2)+n_o^3(n_\tau+1)$ | 250 | 670 |
| the same for 8 vectors | | 2000 | 5300 |
| Arrays of the active space, $m=n_o+100$ | $\frac12m(m+1)$ | 5151 | 5253 |

*Time*, estimated from these counts with the [measured times of G3](../notes/gausslet/g3-gausslet-rhf-notes.md#sizes) for one action on one thread (0.034 s for He, 0.053 H2, 0.062 Be, 0.101 LiH) and a tenth more for $h$: He 2 to 3 minutes, H2 4, Be 12, LiH 20, without the active space, which adds 3 minutes for He and 9 for LiH. Changes of the basis for the $e_k$ are not contained. The formulas agree with the counters of the pilot within 5 %. *Measured in part B* for LiH with $M=250$ on one thread of a shared host: 4.5 s for one vector of the first step and 92 s for one of the second, so 23 minutes for $16+128+8$ vectors, against the limit of 45 minutes for the whole run. *Measured in part D* with the program, beside other runs: He 3.4, H2 4.8, Be 16.4 and LiH 28.4 minutes ([record](../verification/gausslet-mp2.md#part-d-results)). So the module stays **serial**. The vectors are independent, and their sums are formed in their order; threads could share them later without a change of a result.

*Memory*, live vectors of $N$ numbers. Steps 3 to 6: $X$ and $FX$ before the first cut, $2M_0$, their rotated copies $2M$, one batch of 16 with its $n_o$ potentials. Step 7: four blocks with a vector for each of the $n_\tau$ terms, six vectors for each of the $n^2$ ordered active pairs, and twelve more; 16 terms are planned. LiH (127756 functions) in binary64 with $M_0=315$, $M=250$: 1.15 GB for steps 3 to 6 and in step 7 0.5 GB for $X$ and $FX$ and 0.1 GB planned (75 MB in use) for the step. Packed integrals of $m$ functions: $\frac18m(m+1)(m(m+1)+2)$ numbers, 0.11 GB for $m=102$ and **4.1 GB for $m=252$**. The writer and its reader hold them once each. The plan counts the bytes of the type, for MPFR with its limbs, with checked products before any allocation, and refuses above the limit of the input; nothing is streamed.

<a id="random-signs"></a>
**Random signs.** Sign number $\mathbf i$ of vector $k$ is one bit of a fixed 64-bit mixing function of (seed, $k$, position of the site). It has no state, so a vector does not depend on batches, threads, scalar type or the standard library. All numbers are integers modulo $2^{64}$, $\oplus$ is the exclusive or and $\gg$ a shift to the right:

- $m(x)$: $x\leftarrow(x\oplus(x\gg30))\cdot$ `0xBF58476D1CE4E5B9`, $x\leftarrow(x\oplus(x\gg27))\cdot$ `0x94D049BB133111EB`, $x\oplus(x\gg31)$. This is the mixing function of the generator SplitMix64, general numerics, written from memory; no paper or program was consulted for it.
- $c(a,b)=m((a\oplus b)+g)$ with $g=$ `0x9E3779B97F4A7C15`. This chain is MahoQC's own and not the sequence of that generator. That its signs behave as independent ones is tested by [statistics](../verification/gausslet-mp2.md#part-b-record), not proved.
- The sign of site $\mathbf i$ is negative if the highest bit of $c(c(c(0,\text{seed}),2^{40}\,\text{set}+k),\mu(\mathbf i))$ is one, with $k<2^{40}$ and set 0 for $\theta$, 1 for the mean and 2 for $\mathcal L$.

Test values, the first 16 sites:

| Seed, set, $k$ | $c(c(0,\text{seed}),2^{40}\,\text{set}+k)$ | Signs |
| --- | --- | --- |
| 1, 0, 0 | `0x5E41AB087439611E` | `-++-++--+++---++` |
| 1, 1, 0 | `0x3CFBBF17FAE2D225` | `-++++--+--+-+---` |
| $2^{64}-1$, 2, $2^{40}-1$ | `0x8629B863865A987A` | `----+----+-+-+--` |

So the three sets of vectors have different ranges of $k$. The default seed is fixed: equal input gives equal bits with one build and one kernel. The seed is an input, because another one is the simplest check of $\sigma_z$; which one a claim uses is fixed before the run.

<a id="sum"></a>
**Sum of exponentials.** [`GMP-EQ-105`](../derivations/gausslet/gausslet-mp2.md#gmp-eq-105) with $\eta=1.6$ and the end points stated there; 8 to 11 terms. $s_0=0.5$ hartree, $\hat\theta=1.2$. Both are engineering values that influence only the quality of the step; they are constants of the module and no input. $T^\nu$ is that of the preconditioner of G3.

<a id="checks"></a>
## Checks and refusals

| Check | Consequence |
| --- | --- |
| Keys, files, molecule, memory | `invalid_input`, before the first action of $\mathcal V$ |
| Orbitals and record do not fit ([step 5](#reference)) | `numerical_failure` |
| Gaps by the rule of [M6](mp2.md#gates): lowest level in $X$ above the highest occupied one; first active above last frozen. All orbitals frozen: `invalid_input` | `numerical_failure` |
| $a(z)\le0$ with a $y$ that is not zero | `numerical_failure`: a direction below the occupied levels. That is the only test of the gap in the **whole** space, which stays an [assumption](../derivations/gausslet/gausslet-mp2.md#gmp-as-001) |
| $\theta\le0$ | `numerical_failure` |
| Largest element of $X^{\mathsf T}\mathcal R^{ij}XX^{\mathsf T}z'$ for the first vector ([corrected in part B](#implementation-b)) | reported; above the count of the rounding: `numerical_failure` |
| Magnitude of what one step leaves, $1.5\,(\mathcal L+3\hat\sigma)$, above 0.05 mEh | warning: the virtual space is too poor for one step |

*The factor 1.5.* In the [pilot](../notes/gausslet/g5-gausslet-mp2-notes.md#second-pilot) $\mathcal L$ showed 94 to 99 % of the remainder in usable spaces and 85 % in a very poor one. The magnitude is an **estimate**, not a bound, and is printed as one.

Not estimated by a run, and named as such in the output: basis and box, diagonal rule, Gaussian sum; and what one step leaves, if $\hat n=0$.

<a id="program"></a>
## Program

Input version 2 with `system`, `numerics`, `output` and the section `gausslet_mp2`; `method`, `basis`, `symmetry` and `gausslet` are refused:

| Key | Type, default | Meaning |
| --- | --- | --- |
| `gausslet_mp2.reference` | string, required | output document of `mahoqc-gausslet-scf`; its files are looked for beside it |
| `gausslet_mp2.frozen_core` | integer, 0 | lowest orbitals without excitations |
| `gausslet_mp2.functions` | array, required | objects `atom`, `angular_momentum`, `exponents` ($\mathrm{bohr}^{-2}$), one for each shell as in `basis.shells`; at most $\ell=6$ |
| `gausslet_mp2.space` | integer, all | $M$ of the first cut |
| `gausslet_mp2.random_vectors`, `gausslet_mp2.seed` | integers, 128 and 1 | $n_z$, 16 to $2^{24}$; 0 leaves the step out, and the output then has $E^{(2)}[X]$ alone and says so |
| `gausslet_mp2.second_step_vectors` | integer, 8 | $\hat n$, 4 to $2^{24}$; 0 leaves $\mathcal L$ out |
| `gausslet_mp2.active` | object, absent | `orbitals` ($M_{\rm act}$) or `occupation` (smallest $n_p$); `integrals` (Boolean, false) |
| `gausslet_mp2.memory_mib` | integer, 2048 | limit of the planned bytes |

*No default* for the functions, as for the model in [G4](gausslet-executable.md#input): the [manual](../manual/mahoqc-gausslet-mp2.md#measured-settings) has the sets that were measured; those of the samples are smaller. The scalar type must be that of the export.

*Output,* `results`: `energy` (Hartree–Fock total of the export, `correlation`, `total`, and `kind`: `one_step` or `space`), `pairs` ($i$, $j$, S and T: energy in the space, contribution of the step), `opposite_spin`, `same_spin`, `space` (functions given, independent, kept, occupations), `step` (lowering, `standard_deviation`, $\theta$, vectors, seed; `left`: $\mathcal L$, $\hat\sigma$, magnitude), `active_space` (files: orbitals $[N,M_{\rm act}]$, the rotation $[n_o,n_o]$ from the exported to the canonical occupied orbitals, levels, occupations of the natural orbitals; the frozen count; nuclear repulsion; on request $h^{\mathcal X}$ and $(pq\vert rs)$ in packed pairs, occupied first in canonical order, then active ones by level; $E^{(2)}[X_{\rm act}]$), `not_estimated`, `memory`. A fixed sentence says that the correlation energy is a random number with the printed standard deviation and no upper value by itself. It also says that this deviation is that for the fixed length $\theta$ and does not contain how $\theta$ varies with its own vectors. Digests of the reference document and of all its files go to `provenance`.

<a id="full-rank"></a>
*Whole empty space.* If $X$ has all $N-n_o$ functions, there is nothing for the step to find: the residual is rounding alone, and $\theta$ would be a quotient of roundings. The program (part C) then leaves the step out by itself, for exactly this number and not for one near it, however small the residual is. The output has `kind` = `space` and the reason, and no `step`, $\sigma_z$ or $\mathcal L$.

*Order and failures* as in [G4](gausslet-executable.md#order): keys, files, molecule and memory are judged before the first action of $\mathcal V$, all that depends on orbitals and levels after it; files get their names last.

<a id="for-g6"></a>
## What G6 takes from it

- *The space:* $X_{\rm act}$, levels, $h^{\mathcal X}$ and $(pq\vert rs)^{\mathcal X}$. CCSD and CCSD(T) of [`cc`](cc.md) can run on them as on a small AO basis with $S=1$; so [G6](gausslet-cc.md#reuse) does it.
- *The part outside:* $E^{(2)}_1-E^{(2)}[X_{\rm act}]$, for the correction of the coupled-cluster energy. The [pilot](../notes/gausslet/g5-gausslet-mp2-notes.md#active-pilot) shows for He that adding it with the factor one overshoots by about 40 % of it. G6 multiplies it by a [computed ratio](../formulation/gausslet/gausslet-cc.md#gcl-eq-008).
- *Not covered by G5:* errors of the diagonal rule in integrals with three and four virtual orbitals.

<a id="implementation-a"></a>
## Clarified in implementation (part A)

[`reference.hpp`](../../modules/gausslet_mp2/include/mahoqc/gausslet_mp2/reference.hpp), [`virtual_space.hpp`](../../modules/gausslet_mp2/include/mahoqc/gausslet_mp2/virtual_space.hpp) and [`pair_energy.hpp`](../../modules/gausslet_mp2/include/mahoqc/gausslet_mp2/pair_energy.hpp); see the [record](../verification/gausslet-mp2.md#part-a-record).

- *One value for a space.* `VirtualSpace` has $X$, $FX$ (not projected), the levels and the pair integrals $(ia\vert jb)$ of the active pairs $i\le j$. All of them come from the same potentials, so the integrals are formed in `virtual_space.hpp` and not with the energy. Steps 3 and 4 are one pass before the levels are known; then everything is rotated. The integrals of a pair $i=i$ are made symmetric, so $e^{ii}_{\rm T}$ is exactly zero.
- *Functions.* A list has one entry for each nucleus and $\ell$, as the key of the [program](#program), with exponents in $\mathrm{bohr}^{-2}$; for each exponent $m=\ell,\dots,-\ell$. Harmonics are sums of monomials with the exact coefficients of `basis`, at most $\ell=6$.
- *Left out.* Two counts: functions in the occupied space or zero at every site, and functions dependent on the others. The limit $2^{10}M_0\epsilon$ is one for eigenvalues of the overlap, so it is compared with the **square** of the norm that the projection leaves. $M_0$ is the number of given functions. In the second pass nothing may be left out. If no function remains: `invalid_input`.
- *Orthonormality* is measured by the [compensated sums](gausslet-rhf.md#compensated) of G3 for $X$ with itself and with all occupied orbitals, for every space that is returned, and must be at most $2^{10}\epsilon$. The given occupied orbitals and the canonical ones are tested in the same way.
- *Gaps.* The rule of [M6](mp2.md#gates) with $g=\max(d,4r)$; for $r$ stands $\|\mathcal R\|$ of the determinant, which contains every element of $F$ between occupied and virtual orbitals. The scale $L_E$ contains the levels of the space, so steep functions widen the gap that is asked for: in binary32 $d=2.8\times10^{-3}L_E$. Both gaps are tested for each space. All denominators are then below $-2g$ and get no test of their own.
- *Cuts.* The second space follows from the levels and the rotation of the first without an application of an operator. The energies are formed from the rotated integrals. `natural_space` takes the largest number of orbitals and applies the rule for sets of equal occupations itself, so no caller can divide a set; the size of the space that it returns is the number kept. For a cut by the smallest occupation `count_by_occupation` gives that largest number. A first set that is larger than it is refused. A request for more functions than there are keeps all. `subspace` stays the primitive for any orthonormal combinations and knows no occupations.
- *Errors.* Orbitals that are not orthonormal or have a residual above the limit of the caller: `numerical_failure`. All orbitals frozen, wrong lengths, nucleus, exponent, $\ell$: `invalid_input`.
- *Sizes.* `space_sizes` gives upper values for vectors, integrals, matrices and small records before any allocation, for given functions and both cuts, if the caller gives up the space of the given functions after the first cut. The limit itself is compared by the caller. Eigenproblems count with 64 numbers for each row, as in [G3](gausslet-rhf.md#small-problem). Not contained: factors, given orbitals, buffers of the back end.
- *Threads.* The module is serial.

<a id="implementation-b"></a>
## Clarified in implementation (part B)

[`remainder.hpp`](../../modules/gausslet_mp2/include/mahoqc/gausslet_mp2/remainder.hpp) and [`active_space.hpp`](../../modules/gausslet_mp2/include/mahoqc/gausslet_mp2/active_space.hpp); see the [record](../verification/gausslet-mp2.md#part-b-record).

- *One vector at a time* in the place of batches of 16. The columns of a product of matrices are the $n_\tau$ vectors $\Pi e_kz'$ of **one** $z$. A product of matrices may round a column differently if the number of columns changes; here this number is fixed by the sum, so no bit of a sample depends on the other vectors, by construction. It also needs less memory. `Remainder` has the buffers for one thread.
- *A correction of the design.* The table of checks asked for $X^{\mathsf T}\mathcal Rz'=0$. That does not hold: only $X^{\mathsf T}\mathcal R^{ij}X=0$, [`GMP-EQ-006`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-006). The check therefore applies $\mathcal R^{ij}$ to $XX^{\mathsf T}z'$. Its limit is the count of the roundings of an energy in [G3](gausslet-rhf.md#rounding) times $\epsilon$ times $\|c_i\circ\mathcal V|c_j\circ x|\|+4\|\tau^{ij}\|\max_a\|Fx_a\|\|x\|$, $x=XX^{\mathsf T}z'$, an engineering limit. It is a spot check with one vector: it found doubled amplitudes, but it does not prove that amplitudes belong to the space.
- *Ordered pairs.* $\mathcal R^{ij}z$ and $\mathcal D^{ij}z$ for all $n^2$ ordered pairs of active orbitals, in column $i+nj$. $\tau^{ij}$ has the row of $i$; for $i>j$ it is the transpose of the stored one. S and T are formed in the traces.
- *Second step.* $\mathcal A_{ij}\mathcal D^{ij}z'=\Pi F\mathcal D^{ij}z'+\mathcal D^{ij}\Pi Fz'-(\epsilon_i+\epsilon_j)\mathcal D^{ij}z'$, column after column, with one step inside the other.
- *Samples.* Every vector returns $b$ and $a$ of each pair for S and T without the factors 3 and $2-\delta_{ij}$, and their sums with them. `StepEnergy` also has the changes of $e_{\rm S}$ and $e_{\rm T}$, the spin components and the estimate $1.5(\mathcal L+3\hat\sigma)$; the warning belongs to the program.
- *Numbers.* The library takes 2 to $2^{24}$ vectors for a mean, and none or as many for the second step. Every scalar type has all integers up to $2^{24}$. `step_sizes` and `step_energy` refuse other numbers as `invalid_input` before the first vector; the larger lower limits of the [keys](#program) are those of the program. If all $\mathcal Dz$ of the 16 vectors vanish exactly, $\theta=0$ and the energy is $E^{(2)}[X]$. The library does not treat the [whole empty space](#full-rank) in a special way; its caller leaves the step out.
- *Meaning of the deviation.* `deviation` is $\sigma_z$ of the mean for the given $\theta$, with all correlations of pairs and spins. The mean is unbiased for this $\theta$, not for the best one; another set of vectors for $\theta$ would give a slightly different expectation value. It is no bound.
- *Views.* `Remainder` keeps addresses of the reference, the space and its amplitudes, so its constructor refuses temporaries of all three. `step_energy` takes them, because it ends before they do.
- *Sum.* At most 16 terms, for the plan of the memory; this suffices up to about $10^7$ hartree of kinetic energy, more is `unsupported`. The kinetic energy of each axis must be positive.
- *Active space.* `two_body` has $(pq\vert rs)$ for $p\le q$, $r\le s$, $pq\le rs$ with $pq=q(q+1)/2+p$ at the place $rs(rs+1)/2+pq$. 64 potentials are held at once, because the products of all pairs of functions are formed again for each batch. The given space is used as it is; the frozen orbitals are contained.
- *Sizes.* `step_sizes` and `active_sizes` give upper values before any allocation, as `space_sizes` does; the caller compares with the limit.

<a id="implementation-c"></a>
## Clarified in implementation (part C)

[`gausslet_reference.hpp`](../../apps/common/gausslet_reference.hpp) and [`apps/gausslet_mp2/`](../../apps/gausslet_mp2/main.cpp); see the [record](../verification/gausslet-mp2.md#part-c-record). Keys, defaults and members of the [program](#program) are unchanged. What was open:

*Reference.*

- *Path.* Relative to the directory of the input, or absolute, as for an XYZ file. Its files are looked for in the directory of the document, whatever `output.directory` its run had.
- *Also judged:* `provenance.constants_set`; `solver.outcome`, which must be `converged`, and the recorded residual, which must be below the threshold of its run; `occupations`, all 2; charge and multiplicity of the echoed input against the export; the name of the file of the orbitals.
- *Location.* A refusal has the location `gausslet_mp2.reference`, the key of the input that names the document; the text has the file and the place in it. Those of the molecule have `system.geometry` or `system.charge`; another multiplicity than one is refused before the document is read. A document or file that cannot be read is an `io_failure`, as elsewhere.
- *Provenance.* `data_files` follows the [common rule](input-output-schema.md#provenance): the order in which the files are read, and entries stay when something later is refused. The document, kind `gausslet_reference`, is entered when what it says about its run is accepted: program, type, convergence, presence of an export. Then each file, kind `gausslet_reference_file` with the name of the quantity, is entered as soon as the reader of `io` has accepted it with its digest; the orbitals are the last one.
- *Step 5* compares in the preparation type. In binary32 the recorded rounding of the residual is a cautious one, so there the comparison of the Fock matrix is weak, and the energy decides.

*Input.*

- The default of `space` is written into the echo as the number of all given functions. A `space` that is not below the number of the **independent** functions makes no cut, so that the echo gives the same bits.
- `second_step_vectors` has the default 0 if `random_vectors` is 0; another number is refused there, because it would have no effect.
- `active` has exactly one of `orbitals` and `occupation`. Without the key there is no active space, and the echo has no `active`.
- `seed` is 0 to $2^{63}-1$, the integers of the documents. $\ell>6$ is `unsupported`, as in `integrals`.

*Number of functions.* The [limit of dependence](#implementation-a) must be below one, which binary32 reaches with 16384 functions. The program asks the module for this limit right after the plan of the memory, whose refusal goes first; the module refuses the same number after the determinant and the sampling.

*Order.* The second cut and $E^{(2)}[X_{\rm act}]$ come before the step, so that a refusal does not wait for it; integrals and files of the active space come after it. No file is on the disk during the long part.

*Planned bytes.* The largest of these, plus factors and given orbitals, all from `space_sizes`, `step_sizes` and `active_sizes`:

1. the space of the given functions with the first cut, if there is one;
2. the kept space with the second cut and the step;
3. the kept space with the second cut and the integrals. The samples of all vectors are released before the integrals are formed; their numbers for the output are in the document by then.

The numbers after a cut are not known then, so the requested ones are taken, and with `occupation` all kept functions. This can refuse integrals of a cut by the occupation that would fit; the user then sets `space`, `orbitals` or the limit. *Not contained:* the reading of the reference (about three times its arrays), the program, buffers of files and of the back end.

*Output.*

- `energy` has $E^{(2)}[X]$ as `space` and the change by the step as `step`, whose sum is `correlation`, and `reason`: why there is no step, or null. A step whose length is zero is none: `kind` is `space`.
- `pairs` have $e_{\rm S}$ and $e_{\rm T}$ of [`GMP-EQ-003`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-003) without the factors, for orbitals from 0, frozen ones counted.
- `space.occupations` are those of all independent functions, before the first cut; `active_space.occupations` those of the kept ones, before the second.
- `step.residual_in_space` has the number of the [check](#checks) and its limit.
- The packed integrals are a file of one dimension with `symmetry` `none`; the member `order` says in a fixed sentence where an element is. So the [layouts](side-car-format.md) get no new name.
- `not_estimated` begins with the four names of [G4](gausslet-executable.md#errors), `other_solutions` included, because the determinant is that of G4. `virtual_space` follows if nothing judges the space: without a second step or without a step, but not for the whole empty space.
- `thresholds` has `reference_residual`, the limit of step 5 for $\|\mathcal R\|$, and `level_gap`, that of the [gaps](#checks) for the kept space. There is no threshold in the input.
- The warning on the space is the only one. Those of the reference stand in its own document.

*Shared code.* What both programs of the line need stands in [`gausslet_program.hpp`](../../apps/common/gausslet_program.hpp): sections with their echo, back end, output directory, the way from the command line to the document. It was moved out of `mahoqc-gausslet-scf`, whose outputs did not change.

## Scalar types

Every type compiles and runs on small sets. Full systems in binary64 only, where in the small cases tested the statistical error is far above the rounding. Rounding in the wide types is judged by a dense program with 64 bits more than the type. Literals are written by the [rules](scalar-types.md).
