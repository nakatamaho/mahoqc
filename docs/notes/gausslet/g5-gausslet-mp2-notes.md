# G5 notes: second-order energy with gausslets

Non-normative notes, 2026-12-30; the owner accepted the plan the same day. AI assistance: Pi, Claude Opus 5.6; reviewed by Pi, GPT 6.3 Astra, judged and corrected by Pi, Claude Opus 5.6 in another session the same day. No human review. They follow the [G4 notes](g4-executable-notes.md). Results are in the [formulation](../../formulation/gausslet/gausslet-mp2.md), the [derivations](../../derivations/gausslet/gausslet-mp2.md), the [design](../../design/gausslet-mp2.md) and the [verification plan](../../verification/gausslet-mp2.md); all of them follow the [decisions](#owner-questions).

## Scope

*Owner decision, 2026-12-30:* "G5 is MP2, G6 is CC". The [nine questions](#owner-questions) were decided later that day. The scope of G5 is the closed-shell second-order energy for the systems of G3, and an active space of virtual orbitals that coupled cluster can use. No open shell, gradient, relaxed density or added Gaussian.

<a id="sources-read"></a>
## Sources

| Source | Used for |
| --- | --- |
| [M6](../../formulation/mp2/mp2.md), [densities of M10](../../formulation/mp2/mp2-densities.md), G1 to G4 | own work: definition of the energy, natural orbitals, operators, export |
| [White (2026)](../../references/bibliography.md#white-2026), pp. 234101-6 and 7 with Table I, p. 234101-10 | errors of the correlation energy of He in nested bases with added Gaussians: 0.74, 0.22 and 0.10 mEh with 482, 832 and 1428 functions, hardly changed by corrections of the mean field; the error at the cusp falls as the inverse number of functions |
| [Qiu and White (2021)](../../references/bibliography.md#qiu-white-2021), pp. 184107-8 to 10, Eqs. (13) to (18) | a correction of the energy from the double occupancy of the sites. **Not used** |
| [White and Lindsey (2023)](../../references/bibliography.md#white-lindsey-2023), pp. 234112-8 to 10 | the same correction in nested bases; slow convergence of the correlation energy |

Read by the AI drafter on 2026-12-30 as text extracts at these places. No source describes a second-order energy with gausslets. The pair functional, the step, the random traces and the reference programs are derived here from elementary analysis. No program of quantum chemistry was consulted.

<a id="pilot"></a>
## Pilot

Private throw-away scripts (Python with NumPy), **not** in the repository and **no** verification evidence, 2026-12-30, on exports of `mahoqc-gausslet-scf` as G4 part C measured it: W652, $\ell=B=10$, 95 terms, goal $2^{-40}$, `both`, residual $10^{-7}$ hartree. Shared host, up to 16 threads. Energies in **mEh** in all tables of this section.

<a id="whole-pilot"></a>
**The whole basis.** The pilot began with an observation that makes everything else measurable. For atoms and linear molecules all matrices split into [blocks by reflections](../../derivations/gausslet/gausslet-mp2.md#gmp-eq-107), of at most 10648 functions for He, H2 and Be and 33516 for LiH at 0.28, and a dense diagonalization of each gives **all** virtual orbitals: seconds for He at $\gamma=0.35$, about two minutes at 0.28. So the energies below contain no choice of a virtual space.

| $\gamma$ | He, $N$ | He | H2 | Be | LiH |
| --- | --- | --- | --- | --- | --- |
| 0.7 | 2197 | −36.7130 | | | |
| 0.5 | 6859 | −37.1551 | −34.0951 | −75.8360 | −72.5527 |
| 0.35 | 24389 | −37.3207 | −34.2102 | −76.2273 | −72.8062 |
| 0.28 | 50653 | −37.3522 | −34.2318 | −76.2994 | −72.859 ± 0.011 |
| 0.2 | 166375 | −37.379 ± 0.005 | | | |
| *Reference* | | **−37.3775** | **−34.2487** | **−76.3582** | **−72.897** |
| Error at 0.28 | | **0.025** | **0.017** | **0.059** | **0.04 ± 0.01** |

Values with $\pm$ are from the [step](#remainder-pilot) with its standard deviation, because the blocks were not formed. LiH at 0.35 (blocks up to 14592) was added by the judge. The error falls by about 4 from 0.5 to 0.35, as $\gamma^{3.6}$ to $\gamma^{4}$.

<a id="reference-pilot"></a>
**References**, two programs without gausslets or Gaussians:

- *Atoms:* [partial waves](../../derivations/gausslet/gausslet-mp2.md#gmp-eq-110) up to $\ell=30$. He −37.37747 and Be −76.35825; the values change by at most $2\times10^{-5}$ mEh with 45 in place of 30 elements, other orders and other fits of the tail. Pairs of Be: 1s² −40.3450, 1s2s −5.4724, 2s² −30.5409.
- *Two nuclei:* [spheroidal coordinates](../../derivations/gausslet/gausslet-mp2.md#gmp-eq-112) with $\ell\le L$ up to 26. H2 at 1.4 bohr: −34.2445 at $L=24$, −34.2453 at 26, limit −34.2487 with 1 to 3 terms of the tail, spread 0.0001. LiH at 3.015 bohr: −72.8461 at 26, limit −72.8972, spread 0.0003 with 2 to 4 terms. The Hartree–Fock energies of these runs are those of [G3](../../verification/gausslet-rhf.md#c-reference) within $5\times10^{-9}$ hartree.
- *One against the other:* He in the second program (second charge zero, $R=1$ bohr) gives −37.3770, 0.0005 from the first.

This supports references good to a few 0.001 mEh; it does not prove it, because the radial settings were varied for the molecules at $L=16$ only and both programs share their tail law. The plan varies them at the largest $L$ and has wider limits; [part D](../../verification/gausslet-mp2.md#part-d-results) did so and found uncertainties of 0.00002 to 0.0004. Be in the second program (second charge zero, $R=0.5$ bohr, $L\le24$, by the judge) gives the pairs −40.3447, −5.4724 and −30.5401 against −40.3450, −5.4724 and −30.5409 of the first one; so the pair of two different orbitals is checked too.

*Settings of part D* (2026-12-30). The pilot had no record of its atomic elements, so those in the [plan](../../verification/gausslet-mp2.md#settings) are a new choice: 30 elements, the first one near $0.02/Z$ bohr, 40 and 60 bohr. Its iteration for two nuclei asked for a residual of $3\times10^{-10}$ hartree and sometimes missed it for a long time by rounding; the programs of part D ask for $10^{-8}$, since the occupied orbitals enter $E^{(2)}$ in first order and $10^{-8}$ hartree is a thousandth of the limit for atoms. The review of these programs changed the judging script, not the settings ([record](../../verification/gausslet-mp2.md#part-d-correction)).

<a id="spaces-pilot"></a>
**Finite spaces of virtual orbitals**, He at $\gamma=0.35$; error of $E^{(2)}[X]$ against the whole basis:

| Form | Functions: error | Cost | How its error is known |
| --- | --- | --- | --- |
| A. All orbitals | 24388: 0 | $N^3$ in the blocks, impossible without reflections: $N^2=1.6\times10^{10}$ numbers for each pair of LiH | exact |
| B. Natural orbitals of the whole solution, the best finite space | 29: 1.63; 54: 0.90; 90: 0.54; 160: 0.30; 300: 0.15 | needs A first | sum of what is dropped |
| C. Harmonics times Gaussians at the nuclei, sampled at the sites | $\ell\le3$, 84: 0.83; $\ell\le4$, 120: 0.51; $\ell\le6$, 203: 0.32 | $n_oM$ actions of $\mathcal V$, seconds | not from inside |
| the same, cut to natural orbitals | 54: 0.91; 90: 0.58; 160: 0.35 | the same | not from inside |
| D. Coarser gausslets for the virtual orbitals | 2196 ($\gamma=0.7$): 0.61; 6858 (0.5): 0.17, both in their own basis | overlaps between two bases, no identity metric any more | with a third basis |
| E. Pair functions as sums of products | as B | as B | the residual |

- *Mathematics.* For one pair the best approximation of the symmetric matrix $t$ by $M$ products, in the sum of squares, uses its eigenvectors, the natural orbitals. In the energy they need not be the best, but C is already near B and E brings nothing new. **The error of every finite space tried falls about as $1/M$** (an observation), as expected of a cusp that needs ever higher $\ell$. For 0.1 mEh He alone would need about 400 functions.
- *D* needs thousands of functions for what B does with a hundred, and is useless for coupled cluster.

<a id="remainder-pilot"></a>
**F. A small space and one step in the whole one.** [`GMP-EQ-007`](../../formulation/gausslet/gausslet-mp2.md#gmp-eq-007) with the kinetic energy of the pair as approximate inverse. With **exact** traces from the blocks, $s_0=0.5$ hartree, one $\theta$ for all pairs:

| System, $\gamma$ | $M$ | $E^{(2)}[X]-E^{(2)}$ | $E^{(2)}_1-E^{(2)}$ | $\theta$ |
| --- | --- | --- | --- | --- |
| He, 0.35 | 29 | 1.632 | **0.0023** | 1.048 |
| | 90 | 0.536 | 0.0002 | 1.024 |
| | 299 | 0.146 | 0.0000 | 1.012 |
| H2, 0.5 | 29 | 1.486 | 0.0025 | 1.064 |
| | 90 | 0.463 | 0.0002 | 1.034 |
| Be, 0.5 | 54 | 5.215 | 0.0194 | 1.114 |
| | 88 | 3.704 | 0.0079 | 1.091 |
| | 158 | 1.832 | 0.0018 | 1.062 |

With $-b$ alone, that is with $\mathcal P$ taken for the exact inverse, the first row would leave 0.077. $s_0$ between 0 and 1 changes the last digit only (He, H2) or by at most 15 % (Be). So what a small space lacks is almost purely kinetic, and one step finds 99.6 to 99.9 % of it in these systems.

*With random signs*, spaces of form C cut to $M$ natural orbitals. Here $\theta$ came from the **same** vectors, one for each pair with both spins together, and $\pm$ is a jackknife over the vectors; the design has another [estimator](#second-pilot). The rows marked * have exponents with the factor $1+0.6\ell$, the others $1+0.5\ell$, so the two rows for He at 0.28 are two spaces and not one space with two seeds.

| System, $\gamma$ | $M$ | Vectors | $E^{(2)}[X]$ | $E^{(2)}_1$ | Less the blocks | Time, s, up to 8 threads |
| --- | --- | --- | --- | --- | --- | --- |
| He, 0.5 | 60 | 768 | −36.3874 | −37.1536 ± 0.0035 | 0.0015 | 39 |
| | 130 | 768 | −36.8205 | −37.1549 ± 0.0011 | 0.0001 | 37 |
| He, 0.35 * | 110 | 64 | −36.7920 | −37.3112 ± 0.0072 | 0.0095 | 11 |
| He, 0.28 * | 160 | 64 | −36.9800 | −37.3633 ± 0.0045 | −0.0110 | 41 |
| He, 0.28 | 160 | 256 | −36.9726 | −37.3538 ± 0.0020 | −0.0016 | 171 |
| H2, 0.35 | 200 | 64 | −33.8579 | −34.2124 ± 0.0058 | −0.0022 | 24 |
| Be, 0.35 | 100 | 64 | −73.3497 | −76.1718 ± 0.0462 | 0.0555 | 145 |
| LiH, 0.5 | 120 | 64 | −70.5227 | −72.5529 ± 0.0305 | −0.0002 | 41 |
| | 250 | 64 | −71.5952 | −72.5621 ± 0.0106 | −0.0094 | 47 |
| Be, 0.28 | 220 | 64 | −75.1546 | −76.3171 ± 0.0134 | −0.0177 | 430 |
| LiH, 0.35 | 250 | 64 | −71.7253 | −72.8066 ± 0.0111 | −0.0004 | 259 |
| LiH, 0.28 | 250 | 64 | −71.7426 | −72.8590 ± 0.0112 | – | 1100 |

- One vector has a relative deviation of about 0.1 for one pair, so 64 vectors give 1.1 to 1.7 % of the remainder. These rows are related runs and no calibration of $\pm$; that is [below](#second-pilot).
- 14 exponentials ($\eta=1.2$) gave the same energy as 22 within $10^{-4}$, 10 within $10^{-3}$, 8 were too few (0.008).
- *A bad case.* For Be the first list of exponents began at 0.15 and had nothing for the 2s shell. The spaces with 80 and 170 functions lacked 6.2 and 4.7, $\theta$ was 1.23 and 1.31, and the step left 0.5 and 0.4, each $\pm0.23$.

*Equations.* [`GMP-EQ-002`](../../formulation/gausslet/gausslet-mp2.md#gmp-eq-002), [`GMP-EQ-003`](../../formulation/gausslet/gausslet-mp2.md#gmp-eq-003), [`GMP-EQ-006`](../../formulation/gausslet/gausslet-mp2.md#gmp-eq-006), the order of the energies with the best $\theta$ and [`GMP-EQ-106`](../../derivations/gausslet/gausslet-mp2.md#gmp-eq-106) with all sign vectors hold to rounding for random matrices of order 9 (4 for the last) with two occupied orbitals. This is a numerical spot check and no symbolic proof.

<a id="second-pilot"></a>
**What one step leaves** (added by the judge after the review, 2026-12-30). The review showed that $\theta$ near one proves nothing. So a [second step](../../formulation/gausslet/gausslet-mp2.md#gmp-eq-014) was tried. *Exact traces* from the blocks, spaces of form C, one $\theta$ for all pairs and spins:

| System, $\gamma$ | $M$ | $E^{(2)}[X]-E^{(2)}$ | $\theta$ | Left by one step | Shown by a second one | Left with a $\theta$ for each pair and spin |
| --- | --- | --- | --- | --- | --- | --- |
| He, 0.5 | 30 | 1.5104 | 1.047 | 0.00147 | 0.00145 | – |
| He, 0.35 | 30 | 1.6064 | 1.046 | 0.00160 | 0.00158 | – |
| | 110 | 0.4912 | 1.023 | 0.00021 | 0.00020 | – |
| H2, 0.5 | 80 | 0.5701 | 1.038 | 0.00051 | 0.00049 | – |
| | 200 | 0.2988 | 1.031 | 0.00033 | 0.00031 | – |
| Be, 0.5 | 60 | 4.9635 | 1.109 | 0.01681 | 0.01647 | 0.01651 |
| | 100 | 2.6406 | 1.079 | 0.00573 | 0.00562 | 0.00537 |
| | 195 | 1.1611 | 1.070 | 0.00335 | 0.00327 | 0.00242 |
| LiH, 0.5 | 119 | 2.0625 | 1.050 | 0.00300 | 0.00290 | 0.00290 |
| | 250 | 0.9575 | 1.033 | 0.00121 | 0.00115 | 0.00121 |
| *Be, 0.5, nothing for 2s* | 80 | 15.988 | 1.465 | 1.272 | 1.077 | 1.053 |
| | 120 | 15.399 | 1.496 | 1.191 | 1.008 | 1.049 |

- The second step shows 94 to 99 % of what is left in usable spaces and 85 % in a very poor one. So $1.5\mathcal L$ is a fair **estimate** of the magnitude, and no bound.
- One common $\theta$ costs at most 0.001 mEh in usable spaces.

*Random signs* with $\theta$ from 16 other vectors, and $\mathcal L$ from eight:

| System, $\gamma$ | $M$ | Vectors | $E^{(2)}_1$ | Less the blocks | $\mathcal L$ from eight vectors |
| --- | --- | --- | --- | --- | --- |
| LiH, 0.5 | 250 | 64 | −72.5461 ± 0.0084 | 0.0066 | 0.0009 |
| LiH, 0.35 | 250 | 64 | −72.7986 ± 0.0103 | 0.0076 | 0.0011 |
| **LiH, 0.28** | 250 | 64 | −72.8556 ± 0.0110 | – | **0.0012 ± 0.0001** |
| Be, 0.5 | 100 | 64 | −75.8462 ± 0.0491 | −0.0102 | 0.0056 |
| Be, 0.28 | 220 | 64 | −76.3080 ± 0.0111 | −0.0086 | 0.0030 |
| He, 0.28 | 160 | 256 | −37.3527 ± 0.0024 | −0.0005 | 0.0002 |

- **LiH at 0.28:** $1.5(\mathcal L+3\hat\sigma)$ is 0.0023 mEh, a twentieth of the limit of 0.05, and like the values at 0.5 and 0.35, where the whole space is known.
- One vector scatters by about 60 % in $\mathcal L$, now and then by a factor of three. For LiH at 0.5 three sets of eight gave $\hat b=0.00072$, 0.00107 and 0.00094 for 0.00087 exact. So $\hat\sigma$ from eight vectors is itself rough; the distance to the limit makes this harmless.
- *Cost* of $\mathcal L$ for LiH at 0.28: 5440 actions, 10 minutes with 6 threads in NumPy, twice the 80 vectors for the energy. The rows at 0.28 and LiH at 0.35 had $\eta=1.6$, 10 or 11 terms, the rows at 0.5 $\eta=1.2$. With exact traces $\eta=1.6$ leaves 0.0014 in place of 0.0012 for LiH at 0.5.

*Is $\sigma_z$ right?* He at 0.5, $M=130$, **one** space, 40 independent sets of $16+64$ vectors: the results scatter by 0.0041, the printed $\sigma_z$ is 0.0040 on average, and the mean −37.1542 ± 0.0006 agrees with the exact one-step energy −37.1549.

<a id="diagonal-pilot"></a>
**Diagonal rule.** $E^{(2)}$ of the whole basis with the rule less that with [complete integrals from finer sites](../../derivations/gausslet/gausslet-mp2.md#gmp-eq-108), with the same occupied space, complete integrals in the source and in Coulomb and exchange (computed again by the judge; the drafter had diagonalized the changed $F$ as a whole, which changes the numbers by at most 0.002):

| System, $\gamma$ | Finer basis | Error of the rule |
| --- | --- | --- |
| He, 0.5 | 0.35; 0.28; 0.2 | −0.0445; −0.0512; −0.0490 |
| H2, 0.5 | 0.35; 0.28 | −0.0377; −0.0335 |
| Be, 0.5 | 0.35; 0.28 | −0.1185; −0.1204 |
| LiH, 0.5 | 0.35; 0.28 | −0.0611; −0.0715 |
| He, 0.35 | 0.2 | −0.0075 |
| Be, 0.35 | 0.2 | −0.0196 |
| He, 0.28 | 0.2 | −0.0026 |

- It is negative and falls with the spacing. The size at $\gamma=0.5$ is already below the share of 0.4 for all four systems, so the plan uses **that** as the estimate from above for 0.28 and no power law.
- Nearly all of it comes from the source $G^{ij}$; complete integrals in $F$ as well change it by at most 0.010 with the finer basis 0.35 and 0.003 with a finer one.

<a id="gaussian-pilot"></a>
**The same virtual functions as a Gaussian calculation.** `mahoqc-mp2` with uncontracted Gaussians, and $E^{(2)}[X]$ with **these** functions at the sites:

| System, $\gamma$ | Functions, $\ell$ up to | `mahoqc-mp2` | Gausslets, same functions | Difference |
| --- | --- | --- | --- | --- |
| He, 0.35 | 157, 4 | −36.8937 | −36.8768 | 0.017 |
| He, 0.28 | 112, 3 | −36.5537 | −36.5502 | 0.0035 |
| He, 0.28 | 157, 4 | −36.8937 | −36.8896 | 0.0041 |
| H2, 0.28 | 108, 2 | −33.0937 | −33.0940 | −0.0004 |
| H2, 0.28 | 164, 3 | −33.6985 | −33.6966 | 0.0019 |
| H2, 0.28 | 218, 4 | −33.9084 | −33.9061 | 0.0023 |
| LiH, 0.28 | 120, 2 | −69.2407 | −69.2463 | −0.0056 |
| LiH, 0.28 | 183, 3 | −71.0988 | −71.0944 | 0.0044 |

Integrals, Hartree–Fock and program of the two columns are different. This is the strongest single check of the whole way, and it holds without any limit of the basis. It also shows how far Gaussians with $\ell\le3$ are from the limit: 0.55 for H2, 1.8 for LiH.

<a id="active-pilot"></a>
**Active spaces for coupled cluster**, He. For two electrons CCSD is exact, so the lowest state in the active space (full CI) stands for it. $\Delta$ is $E^{(2)}-E^{(2)}[X_{\rm act}]$, $\gamma=0.5$, natural orbitals of the whole solution:

| $M_{\rm act}$ | $E^{(2)}[X_{\rm act}]$ | Correlation energy, full CI | the same $+\Delta$ | Ratio of the last steps, CI to MP2 |
| --- | --- | --- | --- | --- |
| 13 | −33.8756 | −39.8773 | −43.1567 | |
| 29 | −35.6181 | −40.9943 | −42.5312 | 0.64 |
| 54 | −36.3433 | −41.4273 | −42.2391 | 0.60 |
| 90 | −36.6941 | −41.6277 | −42.0887 | 0.57 |

- **The plain correction by MP2 overshoots.** The missing part of the exact energy is only about 0.6 of that of MP2. With this ratio 54 and 90 functions give −41.91 and −41.89, with the factor one −42.24 and −42.09. G6 needs a rule for it.
- *Diagonal rule in this space*, all integrals $(pq\vert rs)$ against complete ones: full CI changes by −0.076, −0.078 and −0.081 for 13, 29 and 54 functions at $\gamma=0.5$ (finer basis 0.35), and by at most 0.002 for 13 to 90 functions at 0.35 (finer basis 0.2). Single integrals $(pp\vert pp)$ of high natural orbitals are wrong by up to 3 mEh at 0.5 and 0.7 at 0.35, but these orbitals have hardly any weight.
- $M_{\rm act}\approx100$ needs about 5000 actions of $\mathcal V$, minutes, and a four-index array of 0.1 GB in packed form.

<a id="answers"></a>
## Answers of the pilot

1. **Virtual space.** Every finite list of virtual orbitals that was tried is too slow for MP2, and none is needed: a small space plus one step gives nearly the energy of the **whole** basis, and a second step measures what is missing. This is a measured approximation in these systems and not an assured one. The small space, cut to natural orbitals, is at the same time what G6 can use.
2. **Diagonal rule:** measurable for all functions against finer sites, below its share already at $\gamma=0.5$.
3. **Limit:** 0.4 mEh for the error of basis and box in $E^{(2)}$ is within reach at the candidate settings with all uncertainties added ([estimate](#share-estimate)). Extra Gaussians, a nested basis or a correction for the cusp are **not needed** for G5.
4. **Main line:** `posthf::mp2`, `cc` and `ci` fit the active space unchanged, with $S=1$; their integral transformation does not fit the whole basis ([table](../../design/gausslet-mp2.md#reuse)).

<a id="share-estimate"></a>
*Estimate of the basis share at 0.28* by the [rule of the plan](../../verification/gausslet-mp2.md#share-rules), from pilot numbers:

| In mEh | He | H2 | Be | LiH |
| --- | --- | --- | --- | --- |
| $\lvert E^{(2)}_1-E^{(2)}_{\rm ref}\rvert$ | 0.025 | 0.017 | 0.059 | 0.04 |
| $\Delta_{\rm d}$ | 0.058 | 0.038 | 0.122 | 0.082 |
| $3\sigma_z+\Lambda_1$, 128 vectors | 0.011 | 0.02 | 0.03 | 0.026 |
| $\lvert\delta_\ell\rvert$ at 0.35 | 0.009 | 0.008 | 0.038 | about 0.02, guessed |
| **Sum**; $\delta_B$ at most 0.0004; limit 0.4 | **0.10** | **0.08** | **0.25** | **0.17** |

The change for $\ell=3$ is $-0.047$, $-0.040$, $-0.153$ and $-0.080$ at $\gamma=0.5$. $u_{\rm ref}$ and the finer sum are not contained. *Measured in part D*, with $u_{\rm ref}$ and without the finer sum, which belongs to the rest: 0.104, 0.077, 0.247 and 0.171 ([record](../../verification/gausslet-mp2.md#part-d-results)).

## Choices and rejected alternatives

| Choice | Rejected, and why |
| --- | --- |
| Small space and one step | *Extrapolation in $M$ or $\ell_{\max}$:* assumes the law it uses, and the error of a finite space is not known. *Iteration to convergence in the whole space:* the step leaves less than the random error already; a second step is used to **measure** that, with few vectors. *Residual directions added to the space:* each brings $1/M$ only |
| Common $\theta$, fixed from other vectors | *$b^2/a$ from the same vectors:* biased towards too low energies, needs a jackknife. *$\theta$ for each pair and spin:* gains nothing here. *$-b$ alone:* leaves thirty times more, and is no upper value |
| Diagonal rule from the blocks at larger $\gamma$ | *Difference of two random energies at 0.28:* contains the difference of what two steps leave, and noise larger than the effect |
| Kinetic energy as approximate inverse | *Laplace transform with $F$ itself:* $e^{-\tau F}$ is not a product of axes and costs tens of actions of $\mathcal V$ for each exponent. *Diagonal of $F$:* a poor model of the kinetic energy here |
| Random signs with a fixed seed | *All unit vectors:* $N$ times 16 actions. *Compression of the residual to low rank:* its singular values fall slowly. *Normal random numbers:* larger variance |
| Harmonics times Gaussians to start | *Natural orbitals of an exact solution:* need it. *Coarser gausslets:* thousands of functions. *Virtual orbitals of the G3 solver:* a handful, made for the occupied ones |
| Correction for the cusp by double occupancies ([Qiu and White](../../references/bibliography.md#qiu-white-2021)) | two fitted parameters from full CI energies; error of the basis is small enough without it |

<a id="papers"></a>
## Papers wished for

None of these is in the repository or was consulted; subjects only, no identifier is given. None blocks parts A to C. None had been supplied when part D was measured (2026-12-30), so its references are [without a published comparison](../../verification/gausslet-mp2.md#published).

- Published limits of the **second-order energy of He and Be** (all electrons, pair energies), for example from partial waves or explicitly correlated functions: comparison for the first reference program.
- The same for **H2 at 1.4 bohr and LiH at 3.015 bohr**, for example with Gaussian geminals: comparison for the second one. This is the most useful one, because there our two programs share only the case of He.
- For G6: limits of CCSD for the same systems, and the exact energies of He and H2.

<a id="open-questions"></a>
## Open questions

- How many functions a heavier atom needs is not known. Be needs about twice as many as He for the same quality of the step.
- The second step was compared with the whole space up to LiH at 0.5 only by exact traces; at 0.28 for LiH nothing but the second step itself measures the remainder. Part D left this so.
- At 0.28 the diagonal rule was computed for He only, in the pilot; part D has it [estimated from 0.5](../../verification/gausslet-mp2.md#part-d-claim).
- Nuclei off the sites were not tried.

<a id="owner-questions"></a>
## Questions to the owner

**Decided on 2026-12-30: all nine as recommended.** Each with the recommendation, which the documents follow.

1. **Method for the energy of the whole basis:** a small space of virtual functions and one step in the whole space, with a second step that measures what is left. *Consequence:* the energy of the whole basis up to a printed estimate, 0.001 to 0.006 mEh in the pilot with usable spaces, plus the statistical error; an estimate and no guarantee. *Otherwise* a finite space alone: simpler by one part, but with an error of 0.3 to 1 mEh that a run cannot see.
2. **Random vectors:** allowed in a production result, with a fixed seed as input and a printed standard deviation. *Consequence:* the energy has a statistical error, about 0.01 mEh with 128 vectors, and a single result can lie below the exact one; equal input still gives equal bits. *Otherwise* the step can be computed for symmetric systems only, or at several hundred times the cost.
3. **Limits and claim:** the shares 0.4 (basis and box), 0.4 (diagonal rule) and 0.2 mEh (rest) for $E^{(2)}$ **by itself**; the total with Hartree–Fock is reported beside it. *Consequence:* claims for each of the two energies; for Be the two basis errors, 0.24 and 0.059, add up to less than 0.4 but near it. *Otherwise* one limit of 0.4 for the sum.
4. **References:** two own programs with two gates between them; parts A to C start without published numbers, D takes them if you supply the [papers](#papers). *Otherwise* wait for the papers first.
5. **Program:** a new one, `mahoqc-gausslet-mp2`, that reads the export of `mahoqc-gausslet-scf`. *Consequence:* no second preparation, one reference for MP2 and CC; users run two programs and repeat `system` in the second input, and a regression case must be able to run two programs. *Otherwise* a section `mp2` in the existing program: one run, but it repeats the Hartree–Fock calculation for each choice of virtual functions.
6. **Core electrons:** all correlated by default and in all measurements; a frozen core is a key and is tested on small sets only. *Otherwise* a frozen core for Be and LiH as well, which needs its own references (both programs can give them).
7. **Former G5** (added Gaussians, nested basis): no number until it starts, and then the next free one. The pilot shows that G5 does not need it. *Otherwise* it becomes G7 now.
8. **What G5 hands to G6:** active natural orbitals, their integrals and the part outside; no rule for a correction of coupled cluster. *Consequence:* G6 begins with the finding that the plain correction overshoots by 40 %, and decides then whether it corrects at all. *Otherwise* G5 also fixes such a rule, for which He alone gives data now.
9. **Closing with a share that is failed or unresolved:** allowed, if the record says so and the [claim](../../verification/gausslet-mp2.md#claim) for that system is reduced as planned; you decide at the closure, and no limit is changed. This concerns LiH above all: at 0.28 its virtual-space share rests on the second step alone, because its blocks would take about 1.5 h with 16 threads and 45 GB or more. *Consequence:* one bad row does not hold up G6. *Otherwise* every share of all four systems must be met: then a failure means larger spaces or a finer basis and new long runs before the closure. Or the blocks for LiH at 0.28 are computed once, so that nothing rests on an estimate.
