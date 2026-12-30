# Verification plan of G5: second-order energy with gausslets

2026-12-30, accepted by the owner the same day; reviewed once by AI and corrected. [Part A](#part-a-record) is implemented, reviewed once by AI, corrected and accepted by the owner. [Part B](#part-b-record) is implemented, reviewed once by AI, corrected and accepted by the owner. [Part C](#part-c-record) is implemented, reviewed once by AI, corrected and accepted by the owner, with the plan of the memory for a cut by the occupation and with `other_solutions` in `not_estimated`. AI assistance: Pi, Claude Opus 5.6; reviews by Pi, GPT 6.3 Astra. It follows the [nine decisions](../notes/gausslet/g5-gausslet-mp2-notes.md#owner-questions). [Notes with the pilot](../notes/gausslet/g5-gausslet-mp2-notes.md),
[formulation](../formulation/gausslet/gausslet-mp2.md),
[derivations](../derivations/gausslet/gausslet-mp2.md),
[design](../design/gausslet-mp2.md). The rules of the [gausslet line](../notes/gausslet/g3-gausslet-rhf-notes.md#decisions-qa) for reviews, long runs and mutations hold.

*Not blind.* All numbers of the pilot were known when the limits below were written.

<a id="oracles"></a>
## Independent checks

| Object | Check | What it shares with production |
| --- | --- | --- |
| $E^{(2)}$ of the whole basis | [Blocks by reflections](../derivations/gausslet/gausslet-mp2.md#gmp-eq-107): all orbitals of the basis, no virtual space, no step, no random vector. Python with NumPy on the exported files. Tested first: no element of $F$ and $\mathcal V$ between blocks, all levels of $\Pi F\Pi$ above the occupied ones | the export |
| $E^{(2)}[X]$, pair energies, natural occupations | dense program on small sets, on the same rounded arrays, with 64 bits more than the type; `posthf::mp2` on the arrays of the active space | small sets: the arrays; `posthf`: $X$ and $\mathcal V$ |
| Functions, interaction and energy together | `mahoqc-mp2` with the **same Gaussians** as basis, against $E^{(2)}[X]$ with these functions at the sites. Integrals, Hartree–Fock and program are different | constants, `linalg` |
| Step, its traces and $\mathcal L$ | the dense program: $\mathcal R$, $\mathcal D$, $\hat{\mathcal R}$ as matrices, each term $b^{ij}_\Lambda$, $a^{ij}_\Lambda$ **by itself**; the module with all $N$ unit vectors | the arrays |
| Diagonal rule | [finer sites](../derivations/gausslet/gausslet-mp2.md#gmp-eq-108) in the blocks, with all orbitals and no random vector, two finer bases; single integrals by [`GPB-EQ-010`](../formulation/gausslet/product-basis.md#gpb-eq-010) | line, $\mathcal V$ of another basis |
| $E^{(2)}_{\rm ref}$ | [partial waves](../derivations/gausslet/gausslet-mp2.md#gmp-eq-110) for He and Be; [two nuclei](../derivations/gausslet/gausslet-mp2.md#gmp-eq-112) for H2, LiH and, with one charge zero, He; published limits when the [papers](../notes/gausslet/g5-gausslet-mp2-notes.md#papers) are here | constants |

<a id="tests"></a>
## Tests on small sets

Sets: S1 to S4 and S8 of [G4](gausslet-executable.md#tests) (1331 to 3375 functions, and few sites), with exports from its program. One thread.

*Departure found in part A:* the three orbitals of S8 are not the lowest ones, because orbitals of p functions lie below the third. So S8 gets s functions only, and the whole space needs another set, [S8n](#part-a-record). Part B must use S8n where the operator has to be positive in the whole space. The plan had S8 in that row; the owner accepted this departure on 2026-12-30.

| Test | Limit | Types |
| --- | --- | --- |
| Functions at the sites, projection, orthonormality; dropped functions counted; one function inside the occupied space | dense program; $2^{10}\epsilon$ | all |
| $\tau$, pair energies S and T, $E_{\rm OS}$, $E_{\rm SS}$, $E^{(2)}[X]$, occupations, in the order of the [design](../design/gausslet-mp2.md#interfaces): given functions, first cut, second cut; a cut through a set of equal occupations; two occupied orbitals; frozen core | counted roundings | all |
| $E^{(2)}[X]$ falls when functions are added; $X$ = all functions gives the whole-space energy | rounding; S3 and S8n | all |
| $E^{(2)}[X_{\rm act}]$ against `posthf::mp2`, which solves again | rounding of both plus $8\,\lvert E^{(2)}\rvert\,\lVert\mathcal R\rVert/\lambda_1$ for its relaxation, an engineering limit, with $\lambda_1$ from the dense program; the projectors of both occupied spaces differ by at most $2\lVert\mathcal R\rVert/\lambda_1$, otherwise it is another solution and the test fails | all; not S8 in binary32, whose residual is too large |
| $(pq\vert rs)^{\mathcal X}$ and $h^{\mathcal X}$, every element, also with three and four virtual orbitals, which $E^{(2)}$ does not see | dense program | all |
| $X^{\mathsf T}\mathcal RX=0$; $\mathcal R$ and $\mathcal D$ applied against dense matrices, with $T$, $F$ and $\Pi$ that do not commute | counted roundings | all |
| Exact traces by unit vectors: each $b^{ij}_\Lambda$, $a^{ij}_\Lambda$, $\hat b,\hat a$, not only the energy; $E^{(2)}\le E^{(2)}_1\le E^{(2)}[X]$ at the best $\theta$; $\mathcal L\le E^{(2)}_1-E^{(2)}$ | rounding | all; MPFR `long` |
| Random path: signs against test values; $b(z)$ and $a(z)$ of 16 single vectors against the dense matrices; same bits for every batch | rounding; exact | all |
| Statistics: mean of 256 independent results with $n_z=64$ against the exact $2\theta b-\theta^2a$ for a fixed $\theta$; their scatter against $\sigma_z$ and against [`GMP-EQ-106`](../derivations/gausslet/gausslet-mp2.md#gmp-eq-106) for the matrix of $q$ | $4$ standard deviations of the mean; 20 % | binary64 |
| Occupied levels shifted to positive values by a constant in $F$ | same $E^{(2)}[X]$, finite grid, ordering as above | all |
| Rotation of the given occupied orbitals among themselves | rounding | binary64 |
| Two far He atoms, box with few sites: twice the energy of one | rounding plus overlap, exact traces | binary64 |
| Every key, every refusal; reference: each check of the [reader](../design/gausslet-mp2.md#reference) broken once (other molecule, orbitals of another run with adapted digest, no Hamiltonian, other type); replay; failures leave no file | as in [G4](gausslet-executable.md#tests) | binary64; ranges by type |

Default tests at most 15 s, `long` ones as in [G3](gausslet-rhf.md#parts).

**Mutations**, about 20: factor 3 of T lost; $2-\delta_{ij}$ lost; $G^{ij}$ for $G^{ji}$; $c_i$ on the wrong side; $\epsilon_i+\epsilon_j$ with one sign; frozen orbital left out of $\Pi$; projection only before the orthonormalization; $\Pi$ missing in the step; exchange missing in $F$ of the virtual functions; $T$ of one axis twice in $e_k$; shift counted twice; factor 2 of $F$ in $a$ lost; $\theta$ from the vectors of the mean; $b/a$ inverted; $\theta\mathcal A\mathcal D$ missing in $\hat{\mathcal R}$; seed ignored; vector dependent on the batch; occupations not of the space but of the full list; set of equal occupations divided; weights missing in the starting functions; pairs of the four-index array exchanged; digest of the reference not tested.

<a id="long"></a>
## Measurements on full systems

Settings of the [candidate](gausslet-executable.md#precision-chain): $\gamma_0=0.28$, $f_{\rm c}=1$, $\ell=B=10$, 95 terms, `both`. Binary64. All electrons correlated. Before part D starts a table with exponents, $M_0$, $M$, seed 1, $n_z=128$, $\hat n=8$ and the settings of the variants is written here and not changed afterwards.

| Quantity | How | Systems |
| --- | --- | --- |
| $E^{(2)}_1$, $\sigma_z$, $\mathcal L$, $\hat\sigma$ | the program | the four at 0.28; LiH also at 0.35 |
| $E^{(2)}$ of the whole basis | blocks | He, H2, Be at 0.28; LiH at 0.35 |
| $\lvert\Delta E^{(2)}_{\rm d}\rvert$ | blocks at $\gamma=0.5$ with the finer bases 0.35 and 0.28 | the four |
| Does it fall? | the same at 0.35 with 0.2 | He, Be |
| $\delta_B,\delta_\Sigma$: changes for $B=20$ and for the finer sum | blocks at $\gamma=0.5$ | the four |
| $\delta_\ell$: change for $\ell=3$ | blocks at $\gamma=0.35$; at 0.5 it is several times larger and would no longer describe the candidate | the four |
| $E^{(2)}_{\rm ref}$, $u_{\rm ref}$ | [programs](#reference-rules) | the four |
| Same functions as in `mahoqc-mp2`, $\ell\le3$; limit 0.02 mEh | the program | He, H2, LiH at 0.28 |

**Checks of the method.** Each is judged once.

1. *Statistics:* $-4\sigma_z\le E^{(2)}_1-E^{(2)}\le4\sigma_z+\Lambda_1$ where the blocks exist, with $\Lambda_1$ of check 2, and $\sigma_z\le0.02$ mEh for all. Results below $E^{(2)}$ within this interval are expected; the exact ordering is tested on the small sets.
2. *What one step leaves:* $\Lambda_1=1.5(\mathcal L+3\hat\sigma)$. Met if $\Lambda_1\le0.05$ mEh. If it is larger, **one** repetition with $4\hat n$ new vectors decides; if it is still larger, the row is *not met*. The factor is fixed now, from the [pilot](../notes/gausslet/g5-gausslet-mp2-notes.md#second-pilot).
3. The exact remainder from the blocks' own matrices ($\theta=b/a$, no random vector) for LiH and Be at $\gamma=0.5$ is at most $1.5\mathcal L$ with exact traces. If not, $\Lambda_1$ is no measure, and check 2 is *unresolved* for all systems.

For LiH at 0.28 there is no block calculation: its share of the virtual space is the **estimate** $\Lambda_1$, supported by checks 1 and 3 at larger $\gamma$. The [pilot](../notes/gausslet/g5-gausslet-mp2-notes.md#second-pilot) had $\mathcal L=0.0012$ and $\Lambda_1=0.0023$ mEh there.

**The diagonal rule** has one definition: $E^{(2)}$ of the blocks with the rule less $E^{(2)}_{\rm c}$ of [`GMP-EQ-013`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-013), with the same $C$, complete integrals in the source and in Coulomb and exchange. Its size at 0.28 is **estimated from above** by that at $\gamma=0.5$, $\Delta_{\rm d}=|\Delta E^{(2)}_{\rm d}(0.5)|$ with 0.28 plus the change between the two finer bases. The only assumption is that the rule does not get worse on a finer grid; He and Be test it at 0.35. No difference of random energies is used, and no power law.

<a id="share-rules"></a>
**Shares** at 0.28, limits as in G3:

| Share | Judged number | Limit, mEh |
| --- | --- | --- |
| Diagonal rule | $\Delta_{\rm d}$ | 0.4 |
| Rest | $3\sigma_z+\Lambda_1+\lvert\delta_\Sigma\rvert$ | 0.2 |
| Basis and box | $\lvert E^{(2)}_1-E^{(2)}_{\rm ref}\rvert+\Delta_{\rm d}+3\sigma_z+\Lambda_1+u_{\rm ref}+\lvert\delta_B\rvert+\lvert\delta_\ell\rvert$ | 0.4 |

The last row contains the other shares as the **uncertainty** of the difference, because they could hide a larger error of the basis by their sign. It is therefore cautious, and the three rows are not added.

<a id="reference-rules"></a>
**References.** *Fixed settings:* atoms $\ell\le30$, two nuclei $L\le26$. *Limit of the tail:* the mean of the values with 2, 3 and 4 terms, all from the last points and again without the very last one. $u_{\rm ref}$ is the sum of: half the range of these six values; the changes for one higher polynomial order, for 1.4 times the elements, for a domain 1.4 times as long, and for a longer domain and finer elements of the potential, each **at the largest $\ell$ or $L$**. Limit 0.01 mEh for atoms, 0.05 for molecules.
*Gates between the programs:* He within 0.01 mEh. For a mixed pair Be with the second charge zero: each pair energy, S and T, after the tail within 0.05 mEh. The programs share finite elements, a Poisson equation and the tail law, so they are not fully independent. If a gate fails, the references of H2 and LiH are *unresolved*.

*Total* $E_{\rm d}+E^{(2)}_1$ against $E_{\rm ref}+E^{(2)}_{\rm ref}$: reported, no gate.

<a id="claim"></a>
**What may be claimed.** Each system is judged by itself, and each share is *met*, *failed* or *unresolved*.

- All three met: the second-order energy of this system with the stated settings, within its shares. Nothing for other systems.
- Reference unresolved: no limit of the basis; only the row *same functions*, that is agreement with the Gaussian program in the same virtual space.
- $\Lambda_1$ not met or unresolved: $E^{(2)}_1$ is reported as an upper value on average, without the word *whole basis*; claimed is $E^{(2)}[X]$ of the stated space with the row *same functions*.
- Another share failed: it is reported as failed; no limit and no setting is changed for it.

G5 may be closed with such a system if the owner decides so at the closure ([decision 9](../notes/gausslet/g5-gausslet-mp2-notes.md#owner-questions)).

<a id="parts"></a>
## Parts, order and time

| | A: virtual space | B: step | C: program | D: references, measurements, closure |
| --- | --- | --- | --- | --- |
| Kind | library, full QA | library, full QA | program, full QA | measurement and documents |
| Content | module, reference, functions, $E^{(2)}[X]$, both cuts, dense program, symbolic program | residual, step, signs, $\theta$, $\mathcal L$, arrays of the active space, `posthf` as a test | reader of the reference, `mahoqc-gausslet-mp2`, `io`, manual, schema, regression cases, samples | reference programs, blocks, finer sites, shares; whole manual, exit review |
| Small cases before the review | S1 to S4, S8 in all types; He at 0.35 with the Gaussians of `mahoqc-mp2` | exact traces; He at 0.35 against the blocks | keys, errors, replay | each script on He at 0.5; limits on made-up numbers |
| Long runs after it | wide types | LiH at 0.28 once: time, memory, $\mathcal L$ | none | the [table](#long), once |
| Accepted if | tests within their limits; row *same functions* for He | tests within their limits; [check 1](#long) for He; LiH at most 45 minutes on one thread | every key tested; bits equal to the module; outputs of the other programs unchanged | table filled, each share judged |
| Mutations | about 8 | about 8 | about 6 | 3 or 4 |
| **Estimated time** | **about 2 h** | **about 2 h 30 min** | **about 3 h** | **about 3 h, then the closure 1 to 3 h** |
| of it the agents: writing, review, correction | 50 min | 55 min | 1 h 10 min | 50 min |
| of it computing: builds, tests, mutations | 1 h 10 min | 1 h 15 min | 1 h 45 min | 1 h 05 min |
| of it computing: long runs, up to 16 threads | beside the rest | 20 min | – | 1 h 05 min |

Order A, B, C; the reference programs of D depend on nothing and can run beside A.

*Basis of the estimate.* AI agents do the parts, as in [G4](gausslet-executable.md#parts), and the times are theirs. The times for builds, reviews and corrections are those that G4 planned.
*Long runs of D*, from logged times of the [pilot](../notes/gausslet/g5-gausslet-mp2-notes.md#second-pilot) and the [cost](../design/gausslet-mp2.md#cost):

| Runs | Basis | Time |
| --- | --- | --- |
| Program: four systems at 0.28, LiH at 0.35 | actions times the time of one | 45 min on one thread, side by side 20 min |
| Blocks: He, H2, Be at 0.28; LiH at 0.35 | logged: 2, 6, 6, 11 min | 25 min, 8 threads |
| Variants in blocks at 0.5 and 0.35 | logged for 9 of 12 | 35 min, 8 threads |
| Finer sites | logged | 20 min, 8 threads |
| References: series in $L$, four variations each at the largest $L$ | the series took 20 min in the pilot | 40 min, 8 threads |

Together a little over an hour with 16 threads, at most 48 GB. No run takes longer than about 20 minutes. Left out for this reason: blocks of LiH at 0.28 (about 1.5 h with 16 threads and 45 GB or more), every random run at a second spacing except LiH, two spaces and two seeds for each system.

Not contained: waiting for the owner, the CI, papers that arrive later.

*Stop rule.* If a part takes twice its estimate, or a long run three times its pilot, work stops and the owner is asked. It also stops if [check 3](#long) fails: then the method, not the test, is wrong.

<a id="part-a-record"></a>
## Part A: record

2026-12-30, implementation by Pi, Claude Opus 5.6; review by Pi, GPT 6.3 Astra; judgement and [correction](#part-a-correction) by Pi, Claude Opus 5.6. Base `a2a2ee6`, GCC 15.2, one thread for each test, shared host. No module of G0 to G4, of `posthf` or of `basis` changed. Final code by Claude Code (Claude Opus 5.6): Release 39 of 39 with the long tests, sanitizers 20 of 20 in binary32 and binary64. Accepted by the owner the same day.

| File | Content |
| --- | --- |
| [`gausslet_mp2`](../../modules/gausslet_mp2) | [module](../design/gausslet-mp2.md#implementation-a): reference, virtual space, energy in it, cuts |
| [`test_space.cpp`](../../modules/gausslet_mp2/tests/test_space.cpp) | probe; it also hands the active space to `scf` and `posthf::mp2` |
| [`mp2_gausslet.py`](../../tools/symbolic/mp2_gausslet.py) | dense program, limits, tests. Standard library only, 64 bits more than the type |
| [`verify_gausslet_mp2.py`](../../tools/symbolic/verify_gausslet_mp2.py) | GMP-TR-001, 002, 003, 006 and 009 in exact algebra |

*Independence of the dense program.* It shares the exported arrays and the reader of G4 with production. Its harmonics come from a recursion, its space from Gram–Schmidt, its eigenvalues from rotations of Jacobi, its operators from dense matrices for up to 125 functions and else from one-dimensional sums. The energy of the whole space comes from the pair equation [`GMP-EQ-002`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-002), whose solution is corrected until it has all digits, without a list of orbitals.

*S8n:* LiH without a charge on $3\times3\times6$ sites, H off the sites, two orbitals; both are the lowest ones among all functions.

*Limits.* The count $\nu$ of the roundings of the energy in [G3](../design/gausslet-rhf.md#rounding) times $\epsilon$, divided by the root of the smallest eigenvalue of the overlap of the functions, is the relative error of the arrays; from it follow those of levels, energies and occupations to first order. A cut space is judged by the occupation that it holds and by its own energies, because near occupations mix by rounding.

**Results**, energies in mEh, binary64. Binary128 and MPFR give the same digits. Binary32, whose arrays have another goal, differs by at most 0.0008.

| Set | Functions, two cuts | $E^{(2)}[X]$ | Left out by a set of equal occupations |
| --- | --- | --- | --- |
| S1 | 14; 9; 4 | −31.330243 | 10 asked, 9 kept; 5 asked, 4 kept |
| S2 | 10; 8; 4 | −26.677103 | |
| S3 | 10; 6; 3 | −6.967855 | 8 asked, 6 kept |
| S4 | 5; 4; 3 | −25.401811 | |
| S8 | 5; 4; 2 | −20.341437 | |
| S8n | 5; 4; 1 | −22.407071 | 2 asked, 1 kept |
| S3, all 124 functions | – | −18.168608 | |
| S8n, all 52 functions | – | −142.878441 | |

- *Shares of the limits*, largest over all types and sets: energies 0.002, single pairs 0.01, levels 0.06, occupations 0.002, functions 0.002, orthonormality 0.05, $FX$ 0.3, pair integrals 0.004. The limits count the worst case, so a fault smaller than about $10^{-12}$ of an energy would pass in binary64.
- *`posthf::mp2`* on the arrays of the active space, S4, S8 and S8n also with a frozen core: within the limit. Its new determinant differs from the given one by at most 0.4 of the allowed projector. $\lambda_1$ is that of the active space, where the relaxation takes place; it is not smaller than that of the whole space, so the limit is the stricter one. Not S8 and S8n in binary32.
- *Other tests:* degrees 0 to 6; a function in the occupied space, one that is zero at every site and one that is given twice; frozen core with a cut by the smallest occupation; orbitals turned among themselves; energies that fall with more functions; refusals, among them that of S8 with p functions; bytes in use at most the planned ones, 25 to 75 % of them.
- **Same functions** as `mahoqc-mp2`: He, $\gamma=0.35$, 24389 functions, 112 virtual ones with $\ell\le3$: −36.53886 against −36.55369, difference 0.0148, limit 0.02. The exponents are those of the pilot; the limit is that of the [table](#long) for 0.28. *Diagnosis, no evidence:* with the same functions the review found +0.0035 mEh at $\gamma=0.28$ against +0.0148 at 0.35, so most of the difference depends on the grid. It does not come mainly from the choice of the occupied orbital: that of the Gaussian basis, sampled at the sites, changes it by only 0.003 mEh at 0.35; how sampling, kinetic energy and interaction share the rest is not measured.

**Mutations**, each in a private copy, binary64: 14 of the implementation, all found, one of them only after an addition; one of the review that survived and two more for the tests of the [correction](#part-a-correction), all found now.

| Change | Found by |
| --- | --- |
| Factor of the triplet part lost; $2-\delta_{ij}$ lost; levels without the offset of the frozen core | pair energies, S8, S8n |
| $c_j$ in the place of $c_i$; $G^{ji}$ for one half of an amplitude | pair energies; occupations |
| Frozen orbital left out of $\Pi$; no second pass | refused by production itself: gap, orthonormality |
| Exchange missing in $F$; potential of one electron of each pair | levels; potential |
| Set of equal occupations divided | number of functions |
| Levels or images of a cut space not rotated | levels; $FX$ of S3, S8, S8n |
| Weights missing | functions |
| Every stored amplitude transposed (*survived the first tests*) | amplitudes, S8, S8n |
| Gap between frozen and active orbitals not tested | refusals |
| Set of equal occupations divided, in the corrected interface | number of functions, S3, S8n; refusals |
| Monomials not normalized | *survived first*, because it changes nothing for $\ell\le2$; the test of degrees 0 to 6 was added |

**Tests:** label `G5`, all 39 passed in Release, `long` ones included, in 9 minutes with 16 processes. Default ones take at most 14 s: all sets in binary32 and 64, S3 in binary128, the symbolic program. `long` are the wide types on the other sets (21 to 110 s in binary128, 47 to 533 s in MPFR, most of it for the export) and the row *same functions* (55 s). With sanitizers the 18 tests in binary32 and 64 passed without a report, at most 96 s; they are `long` there. The wide types and *same functions* did not run there. These numbers are those before the [correction](#part-a-correction); after it the 21 default tests and, in binary128, S8n and the refusals passed again in Release.

**Not covered.** What part B adds; the constant shift of $F$ (occupied levels above zero occur in S3, S8 and S8n); several threads; time and memory of a full LiH, which has 127756 functions at $\gamma=0.28$ (33516 is only its largest [block](../derivations/gausslet/gausslet-mp2.md#gmp-eq-107)); more than 124 virtual functions, except for the energy of He; the amplitudes by themselves beyond 125 sites.

<a id="part-a-correction"></a>
**Review and correction.** The review rebuilt the operators of S8n from the exported files with a program of its own and got the energy of all 52 functions within $4\times10^{-16}$ hartree. It rejected part A for one major finding; no reported number was wrong. Corrected:

- *Major:* `natural_space` took any number of orbitals and so could cut through a set of equal occupations, if its caller did not ask `kept_by_count` first. Now it takes the **largest** number and applies the rule itself, and there is no other function for a cut. The tests call it directly: S8n with 2 asked and 1 kept, S1 and S3, and a first set of three with 1, 2 and 3 asked, of which 1 and 2 are refused.
- *Minor:* the amplitudes, whose order part B needs, are now compared element by element by the signed equation of [`GMP-EQ-005`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-005) in the functions of production, before and after both cuts, on S3, S8 and S8n, the last two with mixed pairs. Each occupied orbital has one sign for all pairs; before, each pair had a free one. Largest share of the limit 0.01 in binary32, 64 and 128.
- *Minor:* two occupied orbitals with equal levels, p functions along $x$ and $y$ on S3, one of them frozen, are refused for the gap between them; without a frozen orbital the same space is accepted.

<a id="part-b-record"></a>
## Part B: record

2026-12-30, implementation by Pi, Claude Opus 5.6; review by Pi, GPT 6.3 Astra; judgement and [correction](#part-b-correction) by Pi, Claude Opus 5.6. Base `6cb275d`, GCC 15.2, one thread for each test, shared host. No module of G0 to G4, of `posthf` or of `basis` and no file of the library of part A changed.

| File | Content |
| --- | --- |
| [`remainder.hpp`](../../modules/gausslet_mp2/include/mahoqc/gausslet_mp2/remainder.hpp), [`active_space.hpp`](../../modules/gausslet_mp2/include/mahoqc/gausslet_mp2/active_space.hpp) | [step, traces, second step; arrays](../design/gausslet-mp2.md#implementation-b) |
| [`mp2_gausslet_step.py`](../../tools/symbolic/mp2_gausslet_step.py) | dense program for the step, with the classes and rules of that of part A; tests |
| [`mp2_gausslet_blocks.py`](../../tools/symbolic/mp2_gausslet_blocks.py) | whole basis by [reflections](../derivations/gausslet/gausslet-mp2.md#gmp-eq-107), NumPy |

*The dense program* has $\mathcal R$, $\mathcal D$ and $\mathcal A\mathcal D$ as matrices. $\mathcal D$ is formed element by element in the eigenvectors of $T$, with the sum of exponentials as a function of $v$, and $a$ as $\mathcal D:\mathcal A\mathcal D$; production uses neither. Limits are, to first order, the roundings of each element of $\mathcal R$ carried to $b$ and $a$; for $\mathcal Dz$ of single vectors they are norms and about $10^4$ times wider.

*Sets.* S8n and a new set **S3w**: S3 with $3\times3\times5$ wider sites, whose occupied level is negative (−0.25). *Shifted levels:* the factors do allow a constant: it is added to the kinetic energy of each distinct axis, with the record of the array. For S3w the level then is +5.7 and $s_{ij}$ changes from $s_0-2\epsilon$ to $s_0$; $E^{(2)}[X]$ stays. The constant is also in the $T$ of the step, so $\theta$ differs.

**Exact traces**, all unit vectors, energies in mEh; space after the first cut. Binary128 and MPFR agree in all digits, binary32 within 0.0008.

| Set | $E^{(2)}$ | $E^{(2)}_1$ | $E^{(2)}[X]$ | Left | $\mathcal L$ | $\theta$ | Terms |
| --- | --- | --- | --- | --- | --- | --- | --- |
| S3 | −18.168608 | −18.034793 | −6.726292 | 0.1338 | 0.1309 | 1.194 | 9 |
| S3w | −42.793871 | −42.652912 | −27.843235 | 0.1410 | 0.1384 | 1.173 | 7 |
| S3w, shifted | −42.793871 | −42.376850 | −27.843235 | 0.4170 | 0.3228 | 1.928 | 8 |
| S8n | −142.878441 | −138.701447 | −19.372726 | 4.1770 | 3.4328 | 1.343 | 10 |

These spaces are poor on purpose; the remainders say nothing about real systems.

- *Shares of the limits*, largest over types and sets: traces of each pair and spin 0.002, second step 0.0008, sum of exponentials 0.06, $h$ 0.002, $(pq\vert rs)$ 0.01, energy with the step 0.01, part in the space 0.01.
- *Random path:* signs against the test values; images and traces of single vectors against the dense matrices, all 16 for the length and one each for the mean and the second step; $\theta$, mean, deviation, changes of the pairs and spin components formed again from the samples; the same bits for a vector alone and in runs of different length; another seed gives other vectors.
- *Statistics*, S8n, 256 results with 64 vectors: mean 116.245 mEh for 116.412 exact, −0.7 standard deviations; deviation of one result 3.900 by [`GMP-EQ-106`](../derivations/gausslet/gausslet-mp2.md#gmp-eq-106), 3.609 from the scatter, 3.893 printed.
- *Two He atoms 100 bohr apart*, 650 functions, against one atom in the same basis with the attraction of the other nucleus taken away: $E^{(2)}[X]$ differs from twice that of one by $3\times10^{-8}$ of it, $b$ and $a$ by $2\times10^{-6}$. Limit $10^{-5}$, set after the first run; the plan had rounding plus overlap. Dipoles of atoms on so few sites, about $1/R^2$, would explain the difference, but no series of distances was computed. So this shows additivity to $10^{-5}$ only; the owner accepted this limit on 2026-12-30.
- *Frozen core and turned orbitals* on S8n. *Arrays:* every element on S3, S3w and S8n, so also those with three and four virtual orbitals, before and after the cut; the 66 pairs of S3w before it need a second batch of two potentials; `posthf::mp2` of part A now takes them from the library, on all sets.
- *Refusals:* occupied orbital above empty levels ($a(z)\le0$), doubled amplitudes, too few or too many vectors, numbers out of range. Planned bytes hold, 32 to 50 % in use for the step. *Not tested:* $\theta\le0$, which a positive $\mathcal P$ hardly allows, and the case that all $\mathcal Dz$ vanish.

**He at $\gamma=0.35$**, 24389 functions, 112 virtual ones, seed 1, 128 vectors (check 1 of the [plan](#long)): $E^{(2)}[X]=-36.53886$, $E^{(2)}_1=-37.32382\pm0.01007$, whole basis by reflections −37.32069. Difference −0.0031 mEh, −0.3 standard deviations: **met**. $\mathcal L=0.00034\pm0.00002$, magnitude 0.0006. 36 s for all vectors. The blocks have no element between them ($2\times10^{-15}$ of the largest), and all their levels are above the occupied one. The test compares with this recorded value where NumPy is missing, as in the image of the CI, and forms it again where it is there.

**Cost pilot** for LiH at $\gamma=0.28$, 127756 functions, $M=250$, 11 terms, one thread, shared host: 4.5 s for one vector of the first step, 92 s for one of the second, 75 MB in use beside the space. $16+128+8$ vectors: 23 minutes, estimated from these two; with the space, 4 minutes at most, about 27 against the limit of 45. So the module has no threads.

<a id="part-b-lih"></a>
**LiH at $\gamma=0.28$**, once, after the correction, seed 1, $16+128+8$ vectors, one thread, shared host: **27 minutes 23 seconds**, limit 45: **met**. The space took 4 minutes, the step 23. The whole process with the 315 given functions had at most 15.9 GiB, files read included. $E^{(2)}[X]=-71.74262$ with 250 functions, $E^{(2)}_1=-72.8520\pm0.0075$ mEh, $\theta=1.027$; opposite spin −71.9572, same spin −0.8948. $\mathcal L=0.0015\pm0.0005$, magnitude 0.0044. The [pilot](../notes/gausslet/g5-gausslet-mp2-notes.md#second-pilot) with other vectors had −72.859 ± 0.011: 0.5 standard deviations of the difference. The export is that of the pilot. The [shares](#long) are judged in part D with the program.

**Mutations**, private copies, binary64, 14, all found:

| Change | Found by |
| --- | --- |
| $T$ of one axis twice in $e_k$; shift counted twice; last $\Pi$ of the step missing; factor 2 of $F$ in $a$ lost; $\tau^{ij}$ not turned for $i>j$ | exact traces |
| $\theta\mathcal A\mathcal D$ missing in $\hat{\mathcal R}$; $\Pi F\mathcal D$ twice in the place of $\mathcal D\Pi F$ | traces of the second step |
| Frozen orbital without exchange in $F$ | frozen core |
| $\theta$ from the vectors of the mean; $b/a$ inverted; seed ignored; factor $1/n_z$ of $\sigma_z^2$ lost | samples, $\theta$, seed, deviation |
| Factor 3 of T lost for $i\ne j$ | sums of the traces, S8n |
| Pairs of the four-index array exchanged | $(pq\vert rs)$ |

**Tests:** label `G5`, all 63 passed in Release with 16 processes, those of part A with the changed probe included. The 12 default tests of part B, names with `step-`, take at most 11 s in binary32 and 64. `long` are the wide types (12 to 40 s in binary128, 54 to 147 s in MPFR), S3 (28 s) and He at 0.35 (57 s). These numbers are those before the [correction](#part-b-correction).

<a id="part-b-correction"></a>
**Review and correction.** The review formed the step of S8n again with a program of its own from the exported arrays; its traces agree with those of production within $1.3\times10^{-16}$ hartree. It found nothing major and four minor points. All were applied:

- `Remainder` accepted temporaries and kept their addresses. It refuses them now, tested at compile time.
- The arrays of the active space were compared only where one batch of 64 potentials holds all pairs, and an omitted second batch passed. S3w before the cut now needs two batches, the last one not full.
- Only two of the 16 vectors for the length were compared with the dense matrices; now all are.
- More than $2^{24}$ vectors were refused in binary32 only after all of them had been computed. Now `step_sizes` and `step_energy` refuse them first, in every type.

Also stated since: what the program does if $X$ is the [whole empty space](../design/gausslet-mp2.md#full-rank), and that $\sigma_z$ holds for the fixed $\theta$.

*Mutations*, one for each changed test, all found: second batch omitted ($(pq\vert rs)$, S3w); fifth vector for the length equal to the fourth (S3w, S8n); no limit in `step_sizes` (refusals); a temporary space allowed (does not compile).
*Tests after it*, Release with 16 processes: the 20 tests of the step on S3w and S8n and of its refusals in all four types, and that of the dependencies, 21 of 21 passed in 146 s; the longest took 9 s in binary64, 40 s in binary128 and 146 s in MPFR. **No number of the library changed**: the probes before and after the correction give the same words for S3w and S8n in all four types, for space, step, sum, arrays, planned bytes and exact traces. So S3, He at 0.35, the far atoms and the statistics were not repeated.
*Final text*, run by the orchestrating agent: label `G5` with the long tests in Release, 63 of 63 passed in 532 s; address and undefined-behaviour sanitizers, the 30 tests in binary32 and 64 that are not `long` in Release or have no type, all passed without a report.

**Not covered.** Several threads; a nucleus off the sites in the step beyond S8n; more than two active orbitals in the step; check 3 of the [plan](#long), which belongs to part D.

<a id="part-c-record"></a>
## Part C: record

2026-12-30, implementation by Pi, Claude Opus 5.6; review by Pi, GPT 6.3 Astra; judgement and [correction](#part-c-correction) by Pi, Claude Opus 5.6. Base `f254e14`, GCC 15.2, Release, one thread for each test, shared host. No module of G0 to G5 changed; `io` got the name of the section.

| File | Content |
| --- | --- |
| [`gausslet_reference.hpp`](../../apps/common/gausslet_reference.hpp) | [reader of the reference](../design/gausslet-mp2.md#reference) |
| [`apps/gausslet_mp2`](../../apps/gausslet_mp2/main.cpp) | program: keys, order, planned bytes, results |
| [`gausslet_program.hpp`](../../apps/common/gausslet_program.hpp) | what both programs share, moved out of `mahoqc-gausslet-scf` |
| [`test_gausslet_mp2.py`](../../apps/gausslet_mp2/tests/test_gausslet_mp2.py) | the program as a process |
| [`gausslet_mp2_checks.py`](../../tools/mahoqc_regression/gausslet_mp2_checks.py) | [checks of the harness](../design/regression-harness.md#gausslet-mp2-checks); cases with [two programs](../design/regression-harness.md#two-programs) |

*Set S9* is He on $3^3$ sites, that of [G4](gausslet-executable.md#part-b-record).

**Results.**

- *Bits.* S3, S8n and S9 in all four types, S1 in all but MPFR, S2 and S4 (frozen core) in binary32 and binary64, each with both cuts, a step, a second step and integrals: energies, pairs, levels, occupations, deviations, length, test of the residual and the four files have the bits of the module, by the probe of parts A and B from the same reference; 77 to 10316 numbers for each set. The samples of single vectors are not in the output; mean, deviation and the sums of the pairs, which are formed from all of them, are compared.
- *Whole empty space.* On S9 the functions span all 26 empty orbitals: no step, $E^{(2)}[X]$ and the reason. With `space` 25 there is a step. The number of all given functions as `space` changes nothing.
- *Reference.* 27 changed documents and exchanged files, among them orbitals of another run and one changed element, both with adapted digests, a changed Fock matrix by $10^{-6}$ and a changed energy by $10^{-9}$ hartree; one bit, a missing end and a missing file for four arrays; three texts that are no document; another place, element, number of nuclei and charge; another scalar type. Each is refused with kind, place and reason.
- *Keys.* The echo of the shortest and of a complete input; every required key missing; unknown keys in every object; wrong kinds; limits from both sides; refused sections.
- *Errors.* Sets of equal occupations at both cuts, no function left, a level below the occupied ones, seen by the functions (S8 with p functions) or by the step only (S8), and plans of 26 GB and more, refused at once. The warning and the names in `not_estimated`.
- *Replay.* A relative reference, a geometry from an XYZ file in angstrom: the echo gives the same document outside `run` and the same four files. Another seed gives another step and the same space.
- *Failures.* A file above the limit of its size, and a final name that cannot be taken: status 1, old files unchanged, no temporary one.
- *Existing programs.* The 12 older programs and `mahoqc-gausslet-scf`, before and after: equal documents outside `run` and the version, and equal files (674), for all 229 inputs of regressions and samples, as they stand.
- *Kernels.* The cases below pass with five kernels of OpenBLAS; the largest change of a compared number is $4\times10^{-14}$ hartree in binary64 and $5\times10^{-6}$ in binary32, for tolerances of at least $1.5\times10^{-10}$ and $8.6\times10^{-4}$.

**Mutations**, private copies, binary64: 16, all found.

| Change | Found by |
| --- | --- |
| Fock matrix or energy of the reference not compared; positions of the nuclei not compared; convergence of the record not judged | `reference` |
| Orthonormality of the orbitals not tested (*survived first*, because the Fock matrix refuses the same case; the test now asks for the reason) | `reference` |
| Digests of the files not listed | `replay` |
| Energy of the space not formed anew after the first cut (refused by the module); frozen core ignored; seed ignored; singlet for triplet in the change of a pair; total energy without the step; deviation of the wrong step; active space of all kept functions | `direct` |
| Rule for the whole space one function too early; no such rule | `whole` |
| Plan without the step | `errors`: the run with $2^{24}$ vectors is not refused and does not end |

**Tests:** label `G5`, names `gausslet-mp2-program-*`: 28, all passed in Release with 16 processes. The 22 default ones take at most 4.4 s. `long` are S3 and S8n in binary128 (33 s) and MPFR (158 s), S1 in binary128 (114 s) and three MPFR ones (19 to 26 s). The default tests of parts A and B, of the G4 program and its export, of `io`, harness, samples, manual and repository rules, and the regression cases of G4 passed too. The references of the new cases with numbers come from an uncommitted state, so the harness refuses them until they are [made again](../design/regression-harness.md#updating-references) from a commit; with the mark taken away in a private copy all eight runs pass. These numbers are those before the [correction](#part-c-correction).

<a id="part-c-correction"></a>
**Review and correction.** The review ran both manual examples and both samples, formed the energies of the active space of LiH, with and without a frozen core, again from the four files with a program of its own (within $5\times10^{-16}$ hartree) and planted three faults. It rejected part C for two major findings; no computed number was wrong. Corrected:

- *Major:* the samples of all vectors were still in memory when the integrals of the active space were formed, but the [plan](../design/gausslet-mp2.md#implementation-c) counts one or the other. They now end before. No test sees this: on few sites the integrals are smaller than the memory of the program itself, and a set that is large enough takes minutes.
- *Major:* texts of manual and sample. Another seed was promised to stay within the printed deviation; for the helium sample seeds 1 and 4 differ by 2.95 of the first one, which is normal. The upper value was stated without its condition, that all empty levels lie above the occupied ones; the share that the second step shows and the size of the rounding were stated beyond what was measured.
- *Minor:* the manual page lacked a refusal, units and conditions of keys.
- *Minor:* `provenance.data_files` had the orbitals first and was empty after a later refusal. It now follows the [common rule](../design/input-output-schema.md#provenance): order of reading, and what was accepted stays. The reader of the export got a parameter for it; `mahoqc-gausslet-scf` does not use it. The test `reference` compares the list for each of its refusals.
- *Minor:* more than 16383 functions in binary32 were refused only after the determinant and the sampling; now before, by the limit of the module, after the refusal for the memory. Tested from both sides.

*Mutations*, one for each changed test, all found: list lost at a refusal (`reference`), orbitals not entered (`replay`), number of functions left to the module (`errors`).
*Tests after it*, Release with 16 processes: the 28 of the program, `long` ones included, and those of the export in binary32, 64 and 128, of `mahoqc-gausslet-scf` in binary32 and 64, of `io`, samples, manual and repository rules, 127 of 127 passed; the longest took 156 s. The eight runs of the new cases passed as above. **No number of the program changed**: the references made again are equal in every member but `data_files`, the times and the digest of the reference document, which contains its own times, and the 12 files of the active space are equal in every bit. `mahoqc-gausslet-scf` gives the same documents and 63 files for the 8 inputs of G4.

*Final text*, run by the orchestrating agent: 120 of 120 tests of the program, of `mahoqc-gausslet-scf` and its export up to binary128, of `io`, samples, manual and repository rules in Release; address and undefined-behaviour sanitizers, 72 of 72 in binary32 and 64, no report.

**Not covered.** A full system through the program (part D), so also its real memory there; other processors; $a(z)=0$ for all vectors, for which `kind` would be `space`.

<a id="regressions"></a>
## Regressions, samples, manual

`regressions/G000005/`: He small (S1) in binary32 and binary64, Be small with a frozen core, H2 small, He on few sites in all types, one refused input (a reference of another molecule). Each needs its reference document of `mahoqc-gausslet-scf`, so the harness must run two programs in a case; that is a change of the [harness](../design/regression-harness.md) in part C. Compared are $E^{(2)}[X]$ and $E^{(2)}_1$ with the rule of [G4](gausslet-executable.md#regressions-samples) for the rounding; with a fixed seed the random part is the same number. All unit vectors are a test of the library and no mode of the program.
*As made in part C:* the names are `gausslet-mp2-he-small`, `-be-frozen`, `-h2-small`, `-he-sites` and `-h2-refused` with the prefix `gausslet-mp2`, each with a [reference case](../design/regression-harness.md#two-programs) of G4. He on few sites runs in binary64, binary128 and MPFR and not in binary32, because its reference has a threshold that binary32 cannot reach; He small covers that type. The second-order energy is of first order in the residual of the reference, so every energy has the tolerance $4(s+\|\mathcal R\|)$ that the reference case has for the parts of its energy. The active space of He on few sites is compared by its energy and levels; signs of orbitals and integrals are free.
Samples: `gausslet-he-mp2`, `gausslet-lih-mp2`, both in coarse bases; settings of the [table](#long) wait for part D. Manual: page `mahoqc-gausslet-mp2.md` with the shares, in the words *measured for these four only*.

<a id="exit-criteria"></a>
## Exit criteria

| Criterion of the [ROADMAP](../../ROADMAP.md#exit-criteria) | For G5 |
| --- | --- |
| 1 | published limits with verified metadata, or a recorded statement that none was supplied |
| 2 | [formulation](../formulation/gausslet/gausslet-mp2.md) and [derivations](../derivations/gausslet/gausslet-mp2.md), prefix `GMP`; symbolic program of part A |
| 3 | [design](../design/gausslet-mp2.md) |
| 4 | module and program in every scalar type on small sets |
| 5 | records of A to D here; every share judged as met, failed or unresolved; for each that is not met the [decision of the owner](../notes/gausslet/g5-gausslet-mp2-notes.md#owner-questions) |
| 6 | cases above and those of every earlier milestone |
| 7 | [derivation map](../provenance/derivation-map.md) |
| 8 | page of the program, whole manual read against the code |
| *Also* | CI for each part, long checks at the closure, exit review, acceptance by the owner |

*Not covered by G5:* open shells, gradients, relaxed densities, charges above 4, more than two nuclei in a measured energy, the error of the diagonal rule in integrals with three and four virtual orbitals, anything of coupled cluster.
