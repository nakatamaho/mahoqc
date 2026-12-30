# Verification plan of G5: second-order energy with gausslets

2026-12-30, accepted by the owner the same day; reviewed once by AI and corrected. [Part A](#part-a-record) is implemented, reviewed once by AI, corrected and accepted by the owner. [Part B](#part-b-record) is implemented, reviewed once by AI, corrected and accepted by the owner. [Part C](#part-c-record) is implemented, reviewed once by AI, corrected and accepted by the owner, with the plan of the memory for a cut by the occupation and with `other_solutions` in `not_estimated`. [Part D](#part-d-record) has its programs, settings and small cases, reviewed once by AI and corrected; its [long runs](#part-d-results) were made once and judged: every row is met. The owner accepted G5 on 2026-12-30 ([exit criteria](#exit-criteria)). AI assistance: Pi, Claude Opus 5.6; reviews by Pi, GPT 6.3 Astra. It follows the [nine decisions](../notes/gausslet/g5-gausslet-mp2-notes.md#owner-questions). [Notes with the pilot](../notes/gausslet/g5-gausslet-mp2-notes.md),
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

Settings of the [candidate](gausslet-executable.md#precision-chain): $\gamma_0=0.28$, $f_{\rm c}=1$, $\ell=B=10$, 95 terms, `both`. Binary64. All electrons correlated. The table with exponents, $M_0$, $M$, seed, vectors and the settings of the variants is [below](#settings); it was written before part D measured anything and is not changed afterwards.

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

The last row contains $\Delta_{\rm d}$, $3\sigma_z$ and $\Lambda_1$ of the other shares, but not $\delta_\Sigma$, as the **uncertainty** of the difference, because they could hide a larger error of the basis by their sign. It is therefore cautious, and the three rows are not added.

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

<a id="settings"></a>
## Settings

Written 2026-12-30, **before any run of the [list](#long-list)** and not changed afterwards. *Not blind:* the settings are those of the [pilot](../notes/gausslet/g5-gausslet-mp2-notes.md#pilot) or near them, and its numbers were known. The same settings stand once in [`measure-gausslet-mp2.py`](../../tools/reference/measure-gausslet-mp2.py), which writes all inputs.

**Systems.** Point nuclei, on the axis $z$, neutral, all electrons correlated. He and Be at the origin; H2 at 0 and 1.4 bohr; LiH with Li at 0 and H at 3.015 bohr, the geometries of [G3](gausslet-rhf.md#references).

**Hartree–Fock**, `mahoqc-gausslet-scf`, binary64: line `w652-1`, core factor 1, outer spacing 10, margin 10 bohr, `both`, 40 bits for the integrals, sum with tolerance $10^{-10}$, range 75 bohr, last node 40000 (95 terms), residual $10^{-7}$ hartree. Starting functions: He 2, 1; H2 1 at each nucleus; Be 4, 2, 1; LiH 3, 1 at Li, 1 at H.

| Name | Change | Strength $\gamma_0$ | Systems |
| --- | --- | --- | --- |
| point | – | 0.28, 0.35, 0.5 | the four |
| fine | – | 0.2 | He, Be |
| `box` | margin 20 | 0.5 | the four |
| `sum` | tolerance $10^{-12}$, range 150 bohr, last node 160000 | 0.5 | the four |
| `outer` | outer spacing 3 | 0.35 | the four |

**Functions and step**, `mahoqc-gausslet-mp2`: seed 1, 128 vectors, 8 for the second step. Exponents $a\,(1+\ell/2)\,b^k$, $0\le k<\max(3,K-\lfloor\ell/2\rfloor)$, rounded to five digits, for each nucleus and $\ell\le\ell_{\max}$:

| System | $\ell_{\max}$ | $a$, $b$, $K$ | $M_0$ | $M$ |
| --- | --- | --- | --- | --- |
| He | 5 | 0.15, 2.6, 6 | 164 | 160 |
| H2 | 4 | 0.06, 2.6, 6 | 240 | 200 |
| Be | 5 | 0.05, 2.7, 9 | 272 | 220 |
| LiH | 4 | Li 0.04, 2.7, 9; H 0.06, 2.6, 6 | 315 | 250 |

LiH at 0.35 and the exact remainders of [check 3](#long) at 0.5 have the same functions and $M$.

**Same functions**, `mahoqc-mp2` and `mahoqc-gausslet-mp2` without a step and without a cut: exponents $a\,b^k$, $k<K$, six digits, for $\ell=0,1,2,3$; smallest eigenvalue of the overlap in `mahoqc-mp2` $10^{-7}$:

| System | $(a,b,K)$ | Functions |
| --- | --- | --- |
| He | (0.12, 2.4, 11), (0.3, 2.3, 8), (0.6, 2.4, 7), (1, 2.5, 6) | 112 |
| H2, each nucleus | (0.04, 2.4, 11), (0.1, 2.4, 6), (0.22, 2.4, 5), (0.38, 2.4, 4) | 164 |
| LiH, Li | (0.025, 2.6, 13), (0.05, 2.5, 9), (0.1, 2.6, 7), (0.17, 2.7, 6) | 117 |
| LiH, H | (0.04, 2.4, 10), (0.08, 2.5, 5), (0.2, 2.6, 4), (0.35, 2.6, 3) | 66 |

**References**, [`gausslet-mp2-reference.py`](../../tools/reference/gausslet-mp2-reference.py): polynomials of order 10; the ends of the elements grow geometrically from the first one to the extent.

| Calculation | Series | Elements | End of the first one | Extent, bohr |
| --- | --- | --- | --- | --- |
| He, partial waves | $\ell=0,\dots,30$ | 30 | $r=0.01$ | 40 |
| Be, partial waves | $\ell=0,\dots,30$ | 30 | $r=0.005$ | 60 |
| H2, two nuclei | $L=16,18,\dots,26$ | 9 | $\xi-1=0.05$ | 25 |
| LiH, two nuclei | the same | 11 | $\xi-1=0.015$ | 28 |
| He with a charge zero at 1 bohr | the same | 10 | $\xi-1=0.02$ | 25 |
| Be with a charge zero at 0.5 bohr | the same | 12 | $\xi-1=0.04$ | 40 |

The potential has the elements of the orbitals. For atoms it is exact beyond them; for two nuclei 37 more elements reach to $10^9$ bohr. The four changes of the [rules](#reference-rules), each alone, for He and Be ($\ell\le30$), H2 and LiH ($L=26$): order 11; elements 42, 42, 13 and 16; extent times 1.4 with one more element, so that the elements stay about as fine; for the potential every element halved and a longer domain, for atoms twice the extent, for two nuclei $10^{10}$ bohr with 58 elements.

<a id="readings"></a>
**Readings where the plan is silent**, fixed at the same time; those on the statistics, on $\Lambda_1$ and its repetition, on the stop rule and on the claims were corrected or added after the [review](#part-d-correction), also before any long run:

- *Statistics.* The rows *rest* and *basis and box* of a system are resolved only if [check 1](#long) is met in **both** parts, the energy and $\sigma_z\le0.02$ mEh; for LiH $\sigma_z$ at 0.28 and at 0.35 and the energy at 0.35. If $\Lambda_1$ has no value, the energy is met inside of $\pm4\sigma_z$ and else unresolved.
- *Which $\Lambda_1$ belongs to what.* That at 0.28 stands in the shares. Check 1 compares at the strength of the blocks and uses $\Lambda_1$ from there: for LiH that at 0.35, for the others the same number. So LiH has two rows of check 2, each with its own repetition if it needs one, and the [claim](#claim) for the whole basis needs both.
- *$\Lambda_1$ above its limit but resolved:* the shares are formed with its value, and only the claim changes.
- *Repetition of check 2:* the judged step stays, with seed 1 and so the same $\theta$. A second run has 40 vectors for the second step, which begin with the eight of the first run; these are taken out of mean and deviation, and $\mathcal L$ and $\hat\sigma$ of the 32 new ones decide. It starts only if $\Lambda_1>0.05$ mEh. If it is needed and missing, the row is unresolved.
- *Diagonal rule.* "It falls" means $|\Delta E^{(2)}_{\rm d}|$ at 0.35 with the finer basis 0.2 at most that at 0.5 with 0.28, for He and for Be. If not, the assumption is wrong and the share is unresolved for all four.
- *Tail.* The six limits are formed for each pair and spin; the fits are linear, so their sums are the limits of the total. Without the last point means that this point is not used at all, neither in the fit nor in the sum. The changes of the settings enter with their magnitudes, as changes of the sum up to the largest $\ell$ or $L$.
- *Gates.* Compared are contributions to the energy, so with the factor 2 of a mixed pair and the factor 3 of T.
- *Single integrals* of $3^3$ products near the nucleus of He, from the finer sites and by quadrature of [`GPB-EQ-010`](../formulation/gausslet/product-basis.md#gpb-eq-010) on each axis: reported, no limit.
- *Stop rule.* After a run that took three times its expected time, after a failed check 3, or when the list has taken twice the 65 minutes of the [table](#parts), nothing more is started, also not by another start; what runs is finished. The exact remainders come first in the list for this reason. A run that is expected to take less than 100 seconds is no long run and has five minutes. The time of the whole part is watched by the orchestrating agent.
- *Claims* name only what is there: the agreement in the same functions only if its row is met, an upper value on average only if check 1 is met. Be has no such row, so without its reference or $\Lambda_1$ nothing beyond the numbers is claimed for it.

<a id="readings-owner"></a>
**Beyond the accepted plan**, accepted by the owner on 2026-12-30 while the long runs were under way and before any result was judged or shown. No limit, setting or share rule is changed; each reading can only make a result *failed* or *unresolved* that would be met without it, except the last two:

1. Check 1, with the part on $\sigma_z$, decides whether the shares *rest* and *basis and box* are resolved.
2. Check 2 is judged for LiH at 0.35 too, and the claim for LiH needs both rows.
3. "It falls" has the stated form for He and Be, and a failure leaves the diagonal share of all four systems unresolved.
4. The gate for Be compares contributions to the energy, with the factors 2 and 3, and not the pair energies $e^{ij}_\Lambda$ themselves.
5. The repetition of check 2 keeps the step and does not count the first eight vectors.
6. Five minutes for short runs in the stop rule.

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

**He at $\gamma=0.35$**, 24389 functions, 112 virtual ones, seed 1, 128 vectors (check 1 of the [plan](#long)): $E^{(2)}[X]=-36.53886$, $E^{(2)}_1=-37.32382\pm0.01007$, whole basis by reflections −37.32069. Difference −0.0031 mEh, −0.3 standard deviations: **met**. $\mathcal L=0.00034\pm0.00002$, magnitude 0.0006. 36 s for all vectors. The blocks have no element between them ($2\times10^{-15}$ of the largest), and all their levels are above the occupied one. The test compares with this recorded value where NumPy is missing and forms it again where it is there.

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

**Tests:** label `G5`, names `gausslet-mp2-program-*`: 28, all passed in Release with 16 processes. The 22 default ones take at most 4.4 s. `long` are S3 and S8n in binary128 (33 s) and MPFR (158 s), S1 in binary128 (114 s) and three MPFR ones (19 to 26 s). The default tests of parts A and B, of the G4 program and its export, of `io`, harness, samples, manual and repository rules, and the regression cases of G4 passed too. The references of the new cases with numbers were [made again](../design/regression-harness.md#updating-references) from a clean build of `5539c24`, all numbers unchanged. These numbers are those before the [correction](#part-c-correction).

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

**Not covered.** A full system through the program, so also its real memory there (since measured in [part D](#part-d-results)); other processors; $a(z)=0$ for all vectors, for which `kind` would be `space`.

<a id="part-d-record"></a>
## Part D: record

*First stage*, 2026-12-30, implementation by Pi, Claude Opus 5.6: programs, settings and small cases; review by Pi, GPT 6.3 Astra; judgement and [correction](#part-d-correction) by Pi, Claude Opus 5.6. No run of the [list](#long-list) was made before the correction.
*Second stage*, the same day: the list once, its judgement, and this [record](#part-d-results) by Pi, Claude Opus 5.6.

| File | Content |
| --- | --- |
| [`gausslet-mp2-reference.py`](../../tools/reference/gausslet-mp2-reference.py) | [partial waves and two nuclei](../derivations/gausslet/gausslet-mp2.md#gmp-eq-110), one task and one file for each series point or change; NumPy |
| [`mp2_gausslet_blocks.py`](../../tools/symbolic/mp2_gausslet_blocks.py) | whole basis, complete integrals from finer sites, exact remainder, single integrals; NumPy |
| [`measure-gausslet-mp2.py`](../../tools/reference/measure-gausslet-mp2.py) | inputs, all runs within a limit of threads and memory, tail, judgement. The judgement reads files only and has exact fractions |

```bash
python3 tools/reference/measure-gausslet-mp2.py list
python3 tools/reference/measure-gausslet-mp2.py run --results <folder> --programs <build>/bin
python3 tools/reference/measure-gausslet-mp2.py judge --results <folder>
```

The SHA-256 of the three programs and the two computing scripts are taken once at the start of the list. A result belongs to them, to its input and to all files of the results it reads, down to the export; it is reused while these stay. `judge` compares the digests with the present files and refuses others, and a result that does not fit is a missing one. Each record has the time and the measured peak of the memory. The [stop rule](#readings) ends the list with status 3. `--small` tries the whole way with He in coarser bases.

*Blocks.* A block with the same parity on two equal axes is divided once more, by the [exchange of these axes](../derivations/gausslet/gausslet-mp2.md#gmp-eq-107). He at 0.35, H2 and LiH at 0.5 with and without this division agree within $10^{-15}$ hartree.

**Small cases**, mEh. The pilot was a private program of the same model, so this is agreement of two programs and no independent evidence.

| Case | Found | Pilot |
| --- | --- | --- |
| Whole basis at 0.5: He; Be; LiH | −37.155061; −75.835997; −72.552716 | the same |
| Whole basis at 0.35: Be | −76.227307 | the same |
| Complete integrals: He at 0.5 from 0.35 and from 0.28 | −37.110515; −37.103896 | the same |
| The same: Be and LiH at 0.5 from 0.35 | −75.717454; −72.491573 | the same |
| Exact remainder and $\mathcal L$, LiH at 0.5, $M=250$ | 0.00140; 0.00132 | the same |
| The same, Be at 0.5, $M=100$, 195 given functions | 0.00629; 0.00616 | 0.00629; 0.00617, made again with the sum of the design |
| Two nuclei: H2, $L=10$; LiH, $L=12$, 16, 20 | −34.198620; −72.363124, −72.675273, −72.784354 | the same within $10^{-6}$ |

- *Against each other:* He with $L\le14$ and the partial waves with $\ell\le10$ differ by 0.0003 after the tail; Be with $L=4,6,8$ and $\ell\le30$ by at most 0.005 for each pair and spin.
- *Against the program:* $E^{(2)}[X]$ of He at 0.5 with 84 functions cut to 40 is −35.951514 from the blocks and from `mahoqc-gausslet-mp2`. $E^{(2)}_1$ there is 0.2 standard deviations from the whole basis.
- *Hartree–Fock energies* of the reference programs differ from [G3](gausslet-rhf.md#c-reference) by $5\times10^{-10}$ hartree (Be, partial waves) to $6\times10^{-9}$ (two nuclei, where the potential ends at $10^9$ bohr).
- *Single integrals*, He at 0.5: the largest difference between finer sites and quadrature falls from 73 mEh, for $(00\vert00)=14.15$ hartree at the nucleus, with the finer basis 0.35 to 2.4 mEh with 0.28.

**Judgement on made-up numbers:** 56, for every row just inside and just outside its limit or with a missing number, each with the rows that must change and no others, and what is formed from files before. **Mutations:** 10, all found, one of them only after an addition (the factor 3 of T in the parts of the energy, lost for both programs alike), and seven more for the [correction](#part-d-correction).

**Tests:** `gausslet-mp2-measure-rules`, 1 s, and `gausslet-mp2-reference-programs`, Be by both programs, 7 to 11 s; the second one is skipped without NumPy. The CI installs NumPy, and there a skipped test is an error.

<a id="part-d-correction"></a>
**Review and correction.** The review checked the partial waves of He with a program of its own (differences on a uniform grid, no finite elements), single integrals of two nuclei by quadrature of the separated kernel, and the blocks by random vectors against the operators on the sites; all agree. It found no wrong equation and rejected the stage for the judging script. Corrected, before any long run:

- The changes of the atomic references kept the last term of the series only, so $u_{\rm ref}$ would have been wrong. Now all terms are added.
- Check 2 for LiH at 0.35 was not judged; the part of check 1 on $\sigma_z$ did not stop the shares; claims named results that were not there ([readings](#readings)).
- The judgement could take a result of old settings or programs. Now the whole chain is compared.
- The repetition of check 2 had another seed and so another $\theta$, that is another step. Now it keeps the step. For He at 0.5 with 40 functions $\mathcal L$ and $\hat\sigma$ of the 32 new vectors, taken out of the two outputs, agree with those from the single samples of the library in 14 digits.
- The stop rule existed on paper only; it was tried with short made-up runs for each of its three reasons.
- *Minor:* the limits of dependence and of equal occupations in the exact remainder are now those of the module; for Be at 0.5 with 220 functions asked it keeps 218. The end of the potential for two nuclei is measured as that of the orbitals, and its effect on differences of levels, $10^{-9}$ hartree, is stated. Reservations of memory: `mahoqc-mp2` 12 GB for LiH, whose integrals are one tensor of 9.0 GB; the space of LiH at 0.28 in `mahoqc-gausslet-mp2` has a measured peak of 1.1 GB (the 15.9 GiB of part B are those of the probe, which writes all numbers as text). The blocks need about six matrices of the largest block, 22 GB for LiH with $\ell=3$ by this measure, 28 are reserved.

The numbers of the small cases above did not change where they were formed again: whole basis of LiH at 0.5 and Be at 0.35, exact remainder of LiH, the whole chain with He.

<a id="long-list"></a>
**Long runs:** 115, in one start, and up to five repetitions if check 2 asks for them. By estimates before the start, from the pilot and the small cases, about 63 minutes with 16 threads and at most 48 GB reserved; LiH takes the longest, 28 minutes for the step at 0.28 on one thread and up to 20 minutes for the blocks with $\ell=3$ at 0.35.

<a id="part-d-results"></a>
**Results**, energies in mEh, $\gamma_0=0.28$ if nothing else is said:

| mEh | He | H2 | Be | LiH |
| --- | --- | --- | --- | --- |
| $E^{(2)}_1\pm\sigma_z$ | −37.3517 ± 0.0035 | −34.2355 ± 0.0054 | −76.3062 ± 0.0095 | −72.8520 ± 0.0075 |
| $\mathcal L\pm\hat\sigma$ | 0.00022 ± 0.00002 | 0.00047 ± 0.00027 | 0.00316 ± 0.00026 | 0.00148 ± 0.00048 |
| $E^{(2)}$ of the whole basis; at | −37.3522; 0.28 | −34.2318; 0.28 | −76.2994; 0.28 | −72.8062; 0.35 |
| $E^{(2)}_1$ less this, at the same strength; in $\sigma_z$ | 0.0005; 0.2 | −0.0037; −0.7 | −0.0068; −0.7 | −0.0017; −0.2 |
| $E^{(2)}_{\rm ref}$; $u_{\rm ref}$ | −37.3775; 0.00002 | −34.2487; 0.00027 | −76.3582; 0.00008 | −72.8972; 0.00039 |
| $E^{(2)}_1-E^{(2)}_{\rm ref}$ | 0.0258 | 0.0131 | 0.0519 | 0.0451 |
| **Share of the diagonal rule**, limit 0.4 | 0.058, met | 0.038, met | 0.122, met | 0.082, met |
| **Rest**, limit 0.2 | 0.011, met | 0.018, met | 0.034, met | 0.027, met |
| **Basis and box** with its uncertainty, limit 0.4 | 0.104, met | 0.077, met | 0.247, met | 0.171, met |
| Same functions as `mahoqc-mp2`, limit 0.02 | 0.0035, met | 0.0019, met | – | 0.0044, met |
| Check 1; check 2 | met; met | met; met | met; met | met; met |

All 39 judged rows are met, so no repetition of check 2 was needed. Sources of the numbers: the judgement of the script, each number entered by a program and compared again with the file.

*What the shares consist of:*

| mEh | He | H2 | Be | LiH |
| --- | --- | --- | --- | --- |
| $\lvert E^{(2)}_1-E^{(2)}_{\rm ref}\rvert$ | 0.0258 | 0.0131 | 0.0519 | 0.0451 |
| $\Delta E^{(2)}_{\rm d}(0.5)$ from the finer basis 0.35; 0.28 | −0.0445; −0.0512 | −0.0377; −0.0335 | −0.1185; −0.1204 | −0.0611; −0.0715 |
| $\Delta_{\rm d}$ | 0.0578 | 0.0377 | 0.1222 | 0.0819 |
| $3\sigma_z$ | 0.0106 | 0.0161 | 0.0284 | 0.0226 |
| $\Lambda_1$, limit 0.05 | 0.0004 | 0.0019 | 0.0059 | 0.0044 |
| $u_{\rm ref}$ | 0.00002 | 0.00027 | 0.00008 | 0.00039 |
| $\delta_B$, at 0.5 | 0.000000 | 0.000001 | 0.000373 | −0.000188 |
| $\delta_\ell$, at 0.35 | −0.0092 | −0.0079 | −0.0382 | −0.0167 |
| $\delta_\Sigma$, at 0.5: magnitude | below 0.000002 | below 0.000002 | below 0.000002 | below 0.000002 |

The share of basis and box is judged **with its uncertainty**: the plain difference from the reference is 17 to 26 % of the judged number; the rest are $\Delta_{\rm d}$, $3\sigma_z$, $\Lambda_1$, $u_{\rm ref}$ and the variants $\delta_B$ and $\delta_\ell$, counted with their magnitudes, because they could hide a larger error by their sign. The three shares are therefore not added.

*Gates, references and the checks at other strengths:*

| Check | Value, mEh | Limit | |
| --- | --- | --- | --- |
| Gate He: two nuclei against partial waves | 0.0005 | 0.0100 | met |
| Gate Be: the same, largest difference of a contribution | 0.0008 | 0.0500 | met |
| $u_{\rm ref}$: He | 0.00002 | 0.01000 | met |
| $u_{\rm ref}$: H2 | 0.00027 | 0.05000 | met |
| $u_{\rm ref}$: Be | 0.00008 | 0.01000 | met |
| $u_{\rm ref}$: LiH | 0.00039 | 0.05000 | met |
| Check 1, LiH at 0.35: $\sigma_z$ | 0.0078 | 0.0200 | met |
| Check 2, LiH at 0.35: $\Lambda_1$ | 0.0023 | 0.0500 | met |
| Check 3, LiH at 0.5: exact remainder against $1.5\mathcal L$ | 0.00140 | 0.00198 | met |
| Check 3, Be at 0.5: the same | 0.00278 | 0.00406 | met |
| It falls, He: $\lvert\Delta E^{(2)}_{\rm d}\rvert$ at 0.35 against 0.5 | 0.0075 | 0.0512 | met |
| It falls, Be: the same | 0.0196 | 0.1204 | met |

*Hartree–Fock and total energy*, with $E_{\rm ref}$ of [G3](gausslet-rhf.md#c-reference); the plan has no gate for them:

| mEh, reported without a limit | He | H2 | Be | LiH |
| --- | --- | --- | --- | --- |
| $E_{\rm d}-E_{\rm ref}$, Hartree–Fock | 0.0426 | 0.0173 | 0.2399 | 0.1088 |
| $E_{\rm d}+E^{(2)}_1-E_{\rm ref}-E^{(2)}_{\rm ref}$ | 0.0683 | 0.0304 | 0.2918 | 0.1539 |

For all four more than half of the total difference is that of Hartree–Fock, whose [shares](gausslet-rhf.md#e-shares) were judged in G3 by themselves. *Also reported:* the single integrals of He at 0.5 differ by at most 2.412 mEh between finer sites (0.28) and quadrature, as in the small case.

<a id="part-d-claim"></a>
**What is claimed**, by the [rules of the plan](#claim), each system by itself:

- He, H2 at 1.4 bohr, Be and LiH at 3.015 bohr: *the second-order energy of this system with the [stated settings](#settings), within its shares.* **Nothing for other systems**, other distances, other settings or nuclei off the sites.

**What of it is an estimate.**

- *LiH at 0.28* has no calculation in the whole basis. What its virtual space lacks is only the estimate $\Lambda_1$ from the second step, supported by checks 1 and 2 at 0.35 and check 3 at 0.5.
- *$\Lambda_1$* is an estimate and no bound for the other three too. Check 1 compares them with the whole basis within $4\sigma_z$, 0.014 to 0.038 mEh, which is wider than $\Lambda_1$ itself. For LiH the [pilot](../notes/gausslet/g5-gausslet-mp2-notes.md#second-pilot) had 0.0023 with other vectors, here it is 0.0044, mostly because of $\hat\sigma$, which eight vectors give only roughly. In check 3 the second step showed 95 % (LiH) and 97 % (Be) of the exact remainder.
- *The diagonal rule at 0.28* was not measured in part D; the [pilot](../notes/gausslet/g5-gausslet-mp2-notes.md#diagonal-pilot) has a number for He only. Its share is the size at 0.5 plus the change between the two finer auxiliary bases, taken as an estimate from above under the assumption that the rule does not get worse on a finer grid. That it falls from 0.5 to 0.35 was tested for He and Be; for H2 and LiH, and for all four from 0.35 to 0.28, it is assumed.
- *Variants:* $\delta_B$ and $\delta_\Sigma$ are from 0.5 and $\delta_\ell$ from 0.35, not from 0.28.
- *References* are limits of a series by an assumed law of the tail. The two programs share finite elements, Poisson equation and this law. The program for two nuclei has gates for He and Be only; no published limit was there for comparison.
- *One seed.* $\sigma_z$ is estimated from the vectors of one run for each system.
- *Not blind:* the pilot had shown nearly these numbers before the limits were written.

**Runs.** 2026-12-30, 18:45 to 19:28, once: 115 of 115 with a result, 43.8 minutes, at most 16 threads and 48 GB reserved, AMD Ryzen Threadripper 3970X, shared host. No stop rule applied. Programs from a clean Release build of `69fe571`, GCC 15.2; SHA-256 `525b56a13d0a55e2…` (`mahoqc-gausslet-scf`), `66947fd0a458a327…` (`mahoqc-gausslet-mp2`), `9515e23c9541b502…` (`mahoqc-mp2`), `26038007ccc1858b…` (`mp2_gausslet_blocks.py`), `c8910e8365009742…` (`gausslet-mp2-reference.py`). Judged once; no limit, setting, share rule or [reading](#readings-owner) was changed, and the owner had accepted the six readings beyond the plan before.
The longest runs, side by side with others; the program uses one thread, the blocks up to eight:

| Run | Minutes | Peak of the memory, MiB |
| --- | --- | --- |
| Program, LiH at 0.28 | 28.4 | 1147 |
| Blocks, LiH at 0.35 with $\ell=3$ | 19.7 | 21354 |
| Program, Be at 0.28 | 16.4 | 621 |
| Program, LiH at 0.35 | 10.1 | 514 |
| Blocks, LiH at 0.35 | 6.5 | 8649 |
| Program, H2 at 0.28 | 4.8 | 514 |
| Complete integrals, Be at 0.35 from 0.2 | 4.7 | 11561 |
| `mahoqc-mp2`, LiH with 183 functions | 4.2 | 8669 |
| Complete integrals, LiH at 0.5 from 0.28 | 3.6 | 13708 |
| Program, He at 0.28 | 3.4 | 266 |

LiH at 0.28 kept 250 functions as asked; at 0.35 it kept 249, because the 250th and the 251st occupation are equal and such a set is not divided.

<a id="thread-correction"></a>
**Correction of two test programs**, 2026-12-30, by the orchestrating agent, Claude Code with Claude Opus 5.6. The CI run of part C failed in four tests of [G4](gausslet-executable.md#part-b-correction), `gausslet-scf-program-24-two-centers`, `-24-two-orbitals`, `-53-two-centers` and `-53-two-orbitals`. The program uses one BLAS thread by default, but the comparison program [`test_output.cpp`](../../apps/gausslet_scf/tests/test_output.cpp) called the modules with the number of the environment, and the bits of a sum depend on it. The failure was reproduced with `OPENBLAS_NUM_THREADS=4`. This program and [`test_space.cpp`](../../modules/gausslet_mp2/tests/test_space.cpp) of G5 now set one thread; after that 41 of 41 tests passed with 4 threads in the environment and with 1. It was a fault of the tests, no computed number was wrong, and neither library nor program changed. The next CI run [passed](#exit-criteria).

<a id="regressions"></a>
## Regressions, samples, manual

`regressions/G000005/`: He small (S1) in binary32 and binary64, Be small with a frozen core, H2 small, He on few sites in all types, one refused input (a reference of another molecule). Each needs its reference document of `mahoqc-gausslet-scf`, so the harness must run two programs in a case; that is a change of the [harness](../design/regression-harness.md) in part C. Compared are $E^{(2)}[X]$ and $E^{(2)}_1$ with the rule of [G4](gausslet-executable.md#regressions-samples) for the rounding; with a fixed seed the random part is the same number. All unit vectors are a test of the library and no mode of the program.
*As made in part C:* the names are `gausslet-mp2-he-small`, `-be-frozen`, `-h2-small`, `-he-sites` and `-h2-refused` with the prefix `gausslet-mp2`, each with a [reference case](../design/regression-harness.md#two-programs) of G4. He on few sites runs in binary64, binary128 and MPFR and not in binary32, because its reference has a threshold that binary32 cannot reach; He small covers that type. The second-order energy is of first order in the residual of the reference, so every energy has the tolerance $4(s+\|\mathcal R\|)$ that the reference case has for the parts of its energy. The active space of He on few sites is compared by its energy and levels; signs of orbitals and integrals are free.
Samples: `gausslet-he-mp2`, `gausslet-lih-mp2`, both in coarse bases; the settings that were measured are in the manual. Manual: page `mahoqc-gausslet-mp2.md` with the shares, in the words *measured for these four only*.

<a id="exit-criteria"></a>
## Exit criteria

State of 2026-12-30. G5 is **closed**; the owner accepted it on 2026-12-30.

| Criterion of the [ROADMAP](../../ROADMAP.md#exit-criteria) | For G5 | State |
| --- | --- | --- |
| 1 | published limits with verified metadata, or a recorded statement that none was supplied | met by the [statement](#published) |
| 2 | [formulation](../formulation/gausslet/gausslet-mp2.md) and [derivations](../derivations/gausslet/gausslet-mp2.md), prefix `GMP`; symbolic program of part A | met |
| 3 | [design](../design/gausslet-mp2.md) | met |
| 4 | module and program in every scalar type on small sets | met, records of [A](#part-a-record), [B](#part-b-record) and [C](#part-c-record) |
| 5 | records of A to D here; every share judged as met, failed or unresolved; for each that is not met the [decision of the owner](../notes/gausslet/g5-gausslet-mp2-notes.md#owner-questions) | met: [all shares met](#part-d-results), so no such decision is needed |
| 6 | cases above and those of every earlier milestone | met: the five cases passed in [part C](#part-c-correction), all cases together in the CI |
| 7 | [derivation map](../provenance/derivation-map.md) | met |
| 8 | page of the program, whole manual read against the code | met: page complete with the measured errors; the examples of the whole manual ran in the [exit review](#exit-review) |
| *Also* | CI for each part | met: that of part C failed in [four tests](#thread-correction); with the correction and part D, commit `c4bbfa4`, `checks` 1166 of 1166, `full` 1485 of 1485 and `full-release` 1690 of 1690 |
| | long checks at the closure | met: same commit, `long` 188 of 188 and `long-mpfr` 97 of 97, started by hand; locally the 57 long tests of the programs and libraries of G4 and G5 for binary64, binary128 and MPFR |
| | exit review | done, [corrected](#exit-review) |
| | acceptance by the owner | parts A to D and G5 as a whole on 2026-12-30 |

<a id="exit-review"></a>
*Exit review*, 2026-12-30, read-only: Pi with GPT 6.3 astra; corrections and judgement by the orchestrating agent, Claude Code with Claude Opus 5.6. The review formed references, shares and checks of all four systems again from the output files with a script of its own: the same 39 outcomes. It ran the examples of the whole manual with the programs of the commit `69fe571`, without builds, whole suites and the calculations that a page calls long; the numbers agree with the text. *Corrected:* the words for what the shares of the diagonal rule and of basis and box contain (no number, limit or outcome changed), one rounded maximum, the labels in the manual, NumPy as a named package of the CI. *Not followed:* one BLAS thread for the older tests of equal bits, since they compare runs in the same environment and passed with 4 threads.

<a id="published"></a>
*Statement for criterion 1.* Until 2026-12-30 no published limit of a second-order energy was supplied for He, Be, H2 or LiH ([papers wished for](../notes/gausslet/g5-gausslet-mp2-notes.md#papers)). None was consulted or compared. The references are those of the two own programs, with the gates above between them. The sources that G5 does use are in the [bibliography](../references/bibliography.md).

*Not covered by G5:* open shells, gradients, relaxed densities, charges above 4, more than two nuclei in a measured energy, the error of the diagonal rule in integrals with three and four virtual orbitals, anything of coupled cluster.
