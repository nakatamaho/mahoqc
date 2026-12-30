# G5 design: second-order energy in `gausslet_mp2`

2026-12-30, accepted by the owner the same day; reviewed once by AI and corrected. Part A is implemented ([what it decided](#implementation-a)), reviewed once by AI and [corrected](../verification/gausslet-mp2.md#part-a-correction). It follows the [nine decisions](../notes/gausslet/g5-gausslet-mp2-notes.md#owner-questions). AI assistance: Pi, Claude Opus 5.6. [Notes with the pilot](../notes/gausslet/g5-gausslet-mp2-notes.md),
[formulation](../formulation/gausslet/gausslet-mp2.md),
[derivations](../derivations/gausslet/gausslet-mp2.md),
[verification plan](../verification/gausslet-mp2.md). It uses [`gausslet_product`](gausslet-product.md), [`gausslet_scf`](gausslet-rhf.md) and the reader of the [export](gausslet-executable.md#format) and changes none of them.

<a id="module"></a>
## Modules and programs

| Place | Content | Part |
| --- | --- | --- |
| `modules/gausslet_mp2/`, **layer 4**, library, templates only | virtual space, energy in it, remainder, natural orbitals, arrays of the active space. Depends on `core`, `linalg`, `system`, `gausslet`, `gausslet_product`, `gausslet_scf`, and on `basis` for its [table of solid harmonics](../formulation/basis/gaussian-basis.md#gbs-eq-015) only; not on `integrals`, `posthf` or `cc`. Its row and its dependencies enter the [architecture](architecture.md) in part A | A, B |
| `apps/common/gausslet_reference.hpp` | [reader of the reference](#reference), also for G6 | C |
| `apps/gausslet_mp2/`, the program `mahoqc-gausslet-mp2` | reads an output document of `mahoqc-gausslet-scf` with its files, writes energies and the active space | C |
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
| `reference.hpp` | `Reference`: factors, canonical occupied orbitals from $c$ and the symmetric part of $C^{\mathsf T}FC$, the rotation, their potential $\varphi=\mathcal Vn$, active range. Refuses orbitals whose residual exceeds a given limit | A |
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

*Time*, estimated from these counts with the [measured times of G3](../notes/gausslet/g3-gausslet-rhf-notes.md#sizes) for one action on one thread (0.034 s for He, 0.053 H2, 0.062 Be, 0.101 LiH) and a tenth more for $h$: He 2 to 3 minutes, H2 4, Be 12, LiH 20, without the active space, which adds 3 minutes for He and 9 for LiH. Changes of the basis for the $e_k$ are not contained. The formulas agree with the counters of the pilot within 5 %. Batches of vectors are independent and read the same factors, so threads can share them; part B measures one LiH run and decides. The sums are formed in the order of the vectors, so the result does not depend on the number of threads.

*Memory*, live vectors of $N$ numbers. Steps 3 to 6: $X$ and $FX$ before the first cut, $2M_0$, their rotated copies $2M$, one batch of 16 with its $n_o$ potentials. Step 7, for each thread: a batch of 16 times ($z$, its transform, $n_o$ potentials, and $r,y$ and one image for each of the $n_o^2$ ordered pairs). LiH (127756 functions) in binary64 with $M_0=315$, $M=250$: 1.15 GB for steps 3 to 6 and 0.5 GB plus 0.3 GB for each thread in step 7. Packed integrals of $m$ functions: $\frac18m(m+1)(m(m+1)+2)$ numbers, 0.11 GB for $m=102$ and **4.1 GB for $m=252$**. The writer and its reader hold them once each. The plan counts the bytes of the type, for MPFR with its limbs, with checked products before any allocation, and refuses above the limit of the input; nothing is streamed.

<a id="random-signs"></a>
**Random signs.** Sign number $\mathbf i$ of vector $k$ is one bit of a fixed 64-bit mixing function of (seed, $k$, position of the site). It has no state, so a vector does not depend on batches, threads, scalar type or the standard library. The generator belongs to the module and is specified in part B with test values. The three sets of vectors for $\theta$, the mean and $\mathcal L$ use different ranges of $k$. The default seed is fixed: equal input gives equal bits with one build and one kernel. The seed is an input, because another one is the simplest check of $\sigma_z$; which one a claim uses is fixed before the run.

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
| Largest element of $X^{\mathsf T}\mathcal Rz'$ in the first batch | reported; above the count of the rounding: `numerical_failure` |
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
| `gausslet_mp2.random_vectors`, `gausslet_mp2.seed` | integers, 128 and 1 | $n_z$, at least 16; 0 leaves the step out, and the output then has $E^{(2)}[X]$ alone and says so |
| `gausslet_mp2.second_step_vectors` | integer, 8 | $\hat n$, at least 4; 0 leaves $\mathcal L$ out |
| `gausslet_mp2.active` | object, absent | `orbitals` ($M_{\rm act}$) or `occupation` (smallest $n_p$); `integrals` (Boolean, false) |
| `gausslet_mp2.memory_mib` | integer, 2048 | limit of the planned bytes |

*No default* for the functions, as for the model in [G4](gausslet-executable.md#input): the samples show sets that were measured. The scalar type must be that of the export.

*Output,* `results`: `energy` (Hartree–Fock total of the export, `correlation`, `total`, and `kind`: `one_step` or `space`), `pairs` ($i$, $j$, S and T: energy in the space, contribution of the step), `opposite_spin`, `same_spin`, `space` (functions given, independent, kept, occupations), `step` (lowering, `standard_deviation`, $\theta$, vectors, seed; `left`: $\mathcal L$, $\hat\sigma$, magnitude), `active_space` (files: orbitals $[N,M_{\rm act}]$, the rotation $[n_o,n_o]$ from the exported to the canonical occupied orbitals, levels, occupations of the natural orbitals; the frozen count; nuclear repulsion; on request $h^{\mathcal X}$ and $(pq\vert rs)$ in packed pairs, occupied first in canonical order, then active ones by level; $E^{(2)}[X_{\rm act}]$), `not_estimated`, `memory`. A fixed sentence says that the correlation energy is a random number with the printed standard deviation and no upper value by itself. Digests of the reference document and of all its files go to `provenance`.

*Order and failures* as in [G4](gausslet-executable.md#order): keys, files, molecule and memory are judged before the first action of $\mathcal V$, all that depends on orbitals and levels after it; files get their names last.

<a id="for-g6"></a>
## What G6 takes from it

- *The space:* $X_{\rm act}$, levels, $h^{\mathcal X}$ and $(pq\vert rs)^{\mathcal X}$. CCSD and CCSD(T) of [`cc`](cc.md) can run on them as on a small AO basis with $S=1$ (*proposed*).
- *The part outside:* $E^{(2)}_1-E^{(2)}[X_{\rm act}]$, for the correction of the coupled-cluster energy. The [pilot](../notes/gausslet/g5-gausslet-mp2-notes.md#active-pilot) shows for He that adding it with the factor one overshoots by about 40 % of it. Whether G6 corrects its energy at all, and how, is not decided.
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

## Scalar types

Every type compiles and runs on small sets. Full systems in binary64 only; the statistical error is far above any rounding there. Rounding in the wide types is judged by a dense program with 64 bits more than the type. Literals are written by the [rules](scalar-types.md).
