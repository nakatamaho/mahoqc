# G6 notes: coupled cluster with gausslets

Non-normative notes, 2026-12-30; reviewed once by AI and [corrected](#review), accepted by the owner on 2026-12-30 with all eight [recommendations](#owner-questions). AI assistance: Pi, Claude Opus 5.6; review by Pi, GPT 6.3 Astra. They follow the [G5 notes](g5-gausslet-mp2-notes.md). Results are in the [formulation](../../formulation/gausslet/gausslet-cc.md), the [derivations](../../derivations/gausslet/gausslet-cc.md), the [design](../../design/gausslet-cc.md) and the [verification plan](../../verification/gausslet-cc.md); all of them follow the decided [questions](#owner-questions). The pilot is kept as it was; the numbers that count are the [results of part C](../../verification/gausslet-cc.md#part-c-results).

## Scope

*Owner decision, 2026-12-30:* "G5 is MP2, G6 is CC". Nothing more was said. *Scope, accepted the same day:* closed-shell CCSD for the systems of G3 in the whole gausslet basis, from an active space and one step; triples in the active space only. No open shell, frozen core or gradient.

<a id="sources-read"></a>
## Sources

Own work: [M9](../../formulation/cc/cc.md), [G5](../../formulation/gausslet/gausslet-mp2.md) with its [record](../../verification/gausslet-mp2.md#part-d-results). No paper was opened for G6, apart from a search in the text of the five gausslet papers of the [bibliography](../../references/bibliography.md) that are at hand for exact energies, which gave no number that is used here. The step for coupled cluster, the use of the ratio and the two reference programs are derived here from elementary analysis. No program of quantum chemistry was consulted.

<a id="pilot"></a>
## Pilot

Private throw-away scripts (Python with NumPy), **not** in the repository and **no** verification evidence, 2026-12-30, on the exports of [part D of G5](../../verification/gausslet-mp2.md#settings). Shared host; 14 threads were the limit, and for some minutes one to seven more ran by mistake. Energies are correlation energies in **mEh** in all tables. *Active orbitals* are virtual ones; the occupied orbitals come on top.

<a id="whole-pilot"></a>
**CCSD of the whole basis.** The reflections of G5 also split the amplitudes of CCSD into blocks. The ladder, for which a program needs integrals with four virtual orbitals, is $\mathcal V\circ\Psi$ on the sites. So CCSD can be solved with **all** functions of the basis, and every form of the correction can be measured against it. For He and H2 this is the exact energy of the basis.

| $\gamma$ | He | H2 | Be | LiH |
| --- | --- | --- | --- | --- |
| 0.5: whole basis, CCSD | −41.8772 | −40.7507 | −93.2961 | −82.7548 |
| second order | −37.1551 | −34.0951 | −75.8360 | −72.5527 |
| functions; time with 7 threads | 6859; 11 s | 10115; 44 s | 12167; 4.5 min | 17199; 37 min |
| 0.35: CCSD | −42.0104 | – | – | – |

With active spaces of 27 orbitals for Be the program of the blocks and one with all integrals of the active space, written separately, agree within $10^{-7}$ mEh; for He with 90 orbitals the full CI energy of the G5 pilot, −41.6277, comes out again.

<a id="forms-pilot"></a>
**Forms of the correction** for what lies outside of $M$ active orbitals, natural orbitals of the whole second-order solution. *Error* is the result less CCSD of the whole basis:

| System, $\gamma$ | $M$ | $E^{(2)}-E^{(2)}[X]$ | Rest of CCSD | Ratio | Error of A, factor one | B, two spaces | **C, residual of CCSD** | C, part of the correction |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| He, 0.5 | 29 | −1.5369 | −0.8830 | 0.575 | −0.654 | −0.102 | −0.021 | 2.4 % |
| | 54 | −0.8118 | −0.4500 | 0.554 | −0.362 | −0.035 | −0.012 | 2.6 % |
| | 90 | −0.4610 | −0.2496 | 0.541 | −0.211 | −0.014 | −0.007 | 2.6 % |
| He, 0.35 | 98 | −0.5009 | −0.2707 | 0.540 | −0.230 | −0.014 | −0.008 | 3.0 % |
| | 248 | −0.1848 | −0.0972 | 0.526 | −0.088 | −0.003 | −0.003 | 2.7 % |
| H2, 0.5 | 60 | −0.7199 | −0.2810 | 0.390 | −0.439 | −0.030 | −0.013 | 4.4 % |
| | 100 | −0.4106 | −0.1547 | 0.377 | −0.256 | −0.013 | −0.007 | 4.4 % |
| | 160 | −0.2323 | −0.0850 | 0.366 | −0.147 | −0.006 | −0.004 | 4.2 % |
| Be, 0.5 | 29 | −12.4676 | −10.1225 | 0.812 | −2.345 | – | +0.044 | 0.4 % |
| | 60 | −4.8771 | −3.4248 | 0.702 | −1.452 | −0.879 | −0.054 | 1.5 % |
| | 99 | −2.9673 | −2.0238 | 0.682 | −0.944 | −0.153 | −0.040 | 1.9 % |
| | 158 | −1.8319 | −1.2281 | 0.670 | −0.604 | −0.056 | −0.025 | 2.0 % |
| | 250 | −1.0730 | −0.7163 | 0.668 | −0.357 | −0.007 | −0.015 | 2.1 % |
| LiH, 0.5 | 100 | −2.4092 | −1.4636 | 0.608 | −0.946 | – | −0.029 | 2.0 % |

- **A. Factor one**, $E_{\rm act}+E^{(2)}-E^{(2)}[X]$: overshoots by the difference between the rest of CCSD and that of the second-order energy. With 13 to 250 orbitals the true ratio is 0.53 to 0.61 for He, 0.37 to 0.41 for H2, 0.67 to 0.81 for Be and 0.61 for LiH. It depends on the system and a little on the space, so **no fixed factor can be right**.
- **B. The ratio seen between two active spaces**, the run before and this one. The run before is not always the row above: for He at 0.35 the pairs are 58, 98 and 160, 248, for H2 at 0.5 30, 60. It needs no new code, but its error is erratic, mostly two to four times that of C and far more for Be with 60 orbitals; it is small only for large spaces.
- **C. The residual of CCSD itself**, [`GCL-EQ-006`](../../formulation/gausslet/gausslet-cc.md#gcl-eq-006), with exact inverse and traces. The error is always of one sign for 60 or more orbitals and 1.5 to 4.4 % of what is added.
- **D. No correction:** the rest itself, 0.1 to 0.25 with 250 or 90 orbitals for He; it falls as $1/M$, so 0.05 for He would need about 500 orbitals, whose tensor has 500 GB.

One step with the kinetic energy in the place of the exact inverse changes C with 60 or more orbitals by at most 0.014 (Be, 60), for He and H2 by less than 0.001. In poor spaces it is more: 0.106 for Be with 29 orbitals.

*Why the factor is not one:* the active space already keeps the electrons apart, so what is still missing at short distance has a smaller source ([derivation](../../derivations/gausslet/gausslet-cc.md#gcl-tr-003)).

<a id="ratio-pilot"></a>
**With random signs.** One application of the residual to a vector costs $n_o+M$ actions of $\mathcal V$, twelve of them make one sample; so vectors are dear, 40 to 100 times those of G5. But the lowerings by CCSD and by the second-order energy from the **same** vector are nearly proportional. Only their ratio $f$ is taken from random vectors, and it multiplies the second-order remainder, which G5 has ([`GCL-EQ-008`](../../formulation/gausslet/gausslet-cc.md#gcl-eq-008)). Standard deviation of **one** vector, from 600 vectors, $\gamma=0.5$, spaces from the functions of G5:

| System | $M$ | Lowering by CCSD; one vector | by the second order; one vector | Correlation | CCSD less $f$ times second order, one vector | $f$ |
| --- | --- | --- | --- | --- | --- | --- |
| He | 60 | −0.436; 0.059 | −0.767; 0.101 | 0.988 | 0.0093 | 0.568 |
| | 99 | −0.246; 0.027 | −0.444; 0.048 | 0.987 | 0.0044 | 0.555 |
| H2 | 60 | −0.345; 0.068 | −0.759; 0.089 | 0.755 | 0.046 | 0.454 |
| | 100 | −0.222; 0.061 | −0.467; 0.055 | 0.807 | 0.043 | 0.476 |
| | 200 | −0.149; 0.062 | −0.292; 0.046 | 0.881 | 0.043 | 0.511 |
| Be | 60 | −3.442; 0.757 | −4.943; 0.922 | 0.993 | 0.142 | 0.696 |
| | 99 | −1.861; 0.310 | −2.832; 0.398 | 0.982 | 0.072 | 0.657 |
| | 200 | −0.524; 0.060 | −1.061; 0.112 | 0.858 | 0.031 | 0.494 |

So 16 vectors give 0.001 for He and 0.018 for Be with 100 orbitals, and 32 vectors 0.008 for H2. For H2 the gain is smaller, and a larger space does not help, only more vectors do.
In these spaces of **given functions** the result with the ratio and exact traces leaves −0.006 (He, 99), −0.008 (H2, 100), −0.039 (Be, 99) and −0.013 (Be, 200), 2.1 to 3.4 % of the correction. The ratio itself depends on the space: 0.476 for H2 here and 0.377 with the best natural orbitals above. Another reason against any fixed factor. *Gain:* the standard deviation of one vector falls by the ratio 6.2 (He, 99), 1.4 (H2, 100), 4.3 (Be, 99) and 1.9 (Be, 200).

<a id="program-pilot"></a>
**The method without noise**, added after the review: exact traces, the **sum of exponentials** of the program in the place of the kinetic inverse, the two cuts of G5 with its functions, against CCSD of the whole basis. This is check 1a of the [plan](../../verification/gausslet-cc.md#check-1) in the pilot:

| System, $\gamma$ | First space; active | $E^{(2)}-E^{(2)}[X_{\rm act}]$ | $f$ | Added | Error | Part of what is added; limit 6 % | $\sigma$ of $E_{\rm cc}$ from one vector, by $f$ | Bias for 16 vectors |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| He, 0.5 | 158; 99 | −0.4442 | 0.5550 | −0.2466 | −0.0062 | 2.5 % | 0.0043 | 0.000003 |
| He, 0.35 | 160; 100 | −0.5353 | 0.5607 | −0.3002 | −0.0090 | 3.0 % | 0.0048 | 0.000005 |
| H2, 0.5 | 200; 100 | −0.4669 | 0.4757 | −0.2226 | −0.0075 | 3.4 % | 0.0433 | 0.00018 |
| Be, 0.5 | 218; 99 | −2.8360 | 0.6568 | −1.8769 | −0.0391 | 2.1 % | 0.0740 | 0.00044 |
| | 218; 150 | −1.5493 | 0.5776 | −0.9058 | −0.0211 | 2.3 % | 0.0428 | 0.00009 |
| LiH, 0.5 | 250; 100 | −2.4438 | 0.6151 | −1.5075 | −0.0293 | 1.9 % | 0.0459 | 0.00022 |

- So the 6 % leave a factor of at least 1.7 in all cases, LiH and Be with its 150 orbitals included. H2 comes nearest. The 6 % were fixed before this measurement and stay.
- The sum of exponentials gives the same errors as the exact kinetic inverse to 0.0001.
- *Expected shares at 0.28*, from these numbers, the way below and G5: virtual space 0.03 for He, 0.04 for H2 with 32 vectors, 0.11 for Be with 150 orbitals (0.18 with 100), 0.13 for LiH. Estimated basis and box: 0.36 for Be, 0.30 for LiH, limit 0.4.

<a id="mf-pilot"></a>
**The whole way at 0.28**, without any matrix $N\times N$, $M_{\rm act}=100$ from **one** cut of the given functions, not the two cuts of the plan, $E^{(2)}$ of the whole basis from [part D](../../verification/gausslet-mp2.md#part-d-results):

| | He | H2 | Be | LiH |
| --- | --- | --- | --- | --- |
| $E^{(2)}[X]$ | −36.7950 | −33.6818 | −73.1703 | −70.2262 |
| $E_{\rm act}$ | −41.7281 | −40.5854 | −91.6199 | −81.4038 |
| $f$; vectors | 0.5593 ± 0.0016; 21 | 0.474 ± 0.022; 14 | 0.659 ± 0.007; 7 | 0.613 ± 0.005; 7 |
| $\Delta E_{\rm S}$ | −0.0001 | −0.0005 | −0.0127 | −0.0043 |
| $E_{\rm cc}$, deviation from $f$ alone | **−42.0399** ± 0.0009 | **−40.8467** ± 0.0119 | **−93.6961** ± 0.0227 | **−83.0186** ± 0.0132 |
| $\sigma_{\rm cc}$ with that of $E^{(2)}_1$ in G5 | 0.0022 | 0.0122 | 0.0235 | 0.0140 |
| $\Lambda_{\rm cc}$ | 0.019 | 0.016 | 0.125 | 0.097 |
| $3\sigma_{\rm cc}+\Lambda_{\rm cc}$, limit 0.2 | 0.025 | 0.052 | 0.195 | 0.139 |
| [Own reference](#reference-pilot) | −42.0442 | −40.8433 | – | – |
| Difference | 0.0043 | −0.0034 | – | – |
| Basis and box with its uncertainty, limit 0.4 | 0.10 | 0.10 | – | – |

- Second-order remainders: whole basis from the blocks for He, H2, Be and $E^{(2)}_1$ for LiH. With $E^{(2)}_1$ of G5 in all four, as the program does it, the results are −42.0395, −40.8485, −93.7004 and −83.0185. $\theta$ came from the same vectors, unlike in the design.
- The small differences for He and H2 are partly chance: at 0.5 the result is known to be 0.007 too low, which hides a part of the basis error.
- For **Be** 7 vectors leave the share just below its limit. 16 vectors would give 0.17. The plan takes 150 active orbitals for Be, which makes the correction and so $\Lambda_{\rm cc}$ smaller ([above](#program-pilot)).
- $X^{\mathsf T}\mathcal QX=0$ holds to rounding, and for He at 0.5 the energy of this way, −41.8856 ± 0.0023 with 60 orbitals and 16 vectors, agrees with −41.8883 from the dense matrices.
- One application of the residual makes $n_o+M_{\rm act}$ actions of $\mathcal V$, 101 and 102, as [derived](../../derivations/gausslet/gausslet-cc.md#gcl-eq-105). The counter showed 103 for two orbitals because a call for the second order was in it.

<a id="size-pilot"></a>
**How large a space `cc` can take.** Its tensor has $m^4$ numbers, $m=n_o+M$: 0.8 GB for 100, 4 GB for 150, 13 GB for 200, 31 GB for 250 in binary64; binary128 twice, MPFR more. The [amplitudes](../../design/cc.md#memory) need less than that, and one iteration for four electrons about $3m^4$ multiply–adds, seconds. The integrals need $\frac12m^2$ actions of $\mathcal V$. So about **200 orbitals in binary64 are the practical end**, and by the tables above **100 are enough** for all four systems, if step C is taken.

**The same generating functions as a Gaussian calculation**, $\gamma=0.28$, `mahoqc-cc` with uncontracted Gaussians and the way of G6 with these functions at the sites, all of them active. The virtual spaces are near but not identical: at the sites the functions are projected against the occupied orbitals of the export and 75, 76 and 88 stay, while the Gaussian calculation has 74, 74 and 86 virtual orbitals beside its own occupied ones. The Hartree–Fock energies differ, for Be by 0.25 mEh; compared are correlation energies. This tests the active calculation, not the correction.

| System | Functions, $\ell$ up to | `mahoqc-cc`: CCSD; (T) | Gausslets | Difference |
| --- | --- | --- | --- | --- |
| He | 75, 3 | −41.5802 | −41.5774 | 0.0027 |
| Be | 76, 3 | −90.6506; −0.6022 | −90.6472; −0.6021 | 0.0034; 0.0001 |
| LiH | 88, 2 | −79.0348; −0.1511 | −79.0373; −0.1512 | −0.0025; −0.0001 |

The numbers of the column *functions* are those of the Gaussian basis. `mahoqc-cc` took 8, 10 and 33 s for this with its integrals, and its CCSD plan was at most 15 MiB.

<a id="diagonal-pilot"></a>
**Diagonal rule**, $\gamma=0.5$, all integrals of the active space complete from the finer sites 0.28; rule less complete, correlation energies. The finer sites are a substitute for complete integrals (the norms of the carried functions are off by up to 0.0012):

| System | $M$ | $E^{(2)}[X]$ | CCSD | of it by integrals with 3 and 4 virtual orbitals | $E_{(\mathrm T)}$ |
| --- | --- | --- | --- | --- | --- |
| He | 30 | −0.0125 | −0.0101 | +0.0032 | |
| | 60 | −0.0191 | −0.0137 | +0.0049 | |
| | 100 | −0.0268 | −0.0175 | +0.0071 | |
| H2 | 60 | −0.0101 | −0.0062 | +0.0028 | |
| | 100 | −0.0139 | −0.0076 | +0.0039 | |
| Be | 30 | −0.0130 | −0.0192 | +0.0008 | 0.0000 |
| | 60 | −0.0201 | −0.0212 | +0.0020 | 0.0000 |
| | 100 | −0.0294 | −0.0260 | +0.0035 | −0.0001 |
| LiH | 60 | −0.0126 | −0.0091 | +0.0024 | 0.0000 |
| | 100 | −0.0181 | −0.0124 | +0.0036 | 0.0000 |

- Integrals with three and four virtual orbitals are **harmless**: at most 0.007 mEh at the coarse spacing 0.5, and of the other sign than the rest. Single ones are wrong by up to 17 mEh (He), but belong to orbitals of small weight.
- With 100 orbitals the error in CCSD is smaller than that in the second-order energy; for Be with 30 and 60 it is not. So the number of G5 for all functions, $\Delta_{\rm d}$ = 0.04 to 0.12 mEh at 0.5 and less at 0.28, serves as the estimate from above. That this holds for the whole space and at 0.28 is an assumption.
- The first G5 pilot had −0.08 for the **total** energy of He with the finer basis 0.35; the numbers here are correlation energies, without the change of the Hartree–Fock energy (+0.024 for He with 0.28), which G3 judges.

<a id="triples-pilot"></a>
**Triples** in the active space, $\gamma=0.5$, mEh: Be −0.4140, −0.5532, −0.6068 and −0.6271 with 30, 60, 100 and 150 orbitals; LiH −0.1496 and −0.1592 with 60 and 100, and −0.1596 with 100 at 0.28. If the rest falls as $1/M$, an assumption, 100 orbitals lack about 0.06 for Be and 0.015 for LiH. The diagonal rule changes them by 0.0001 at most.

<a id="reference-pilot"></a>
**References for two electrons**, own programs without gausslets:

- *He, functions of the three distances* ([`GCL-EQ-107`](../../derivations/gausslet/gausslet-cc.md#gcl-eq-107)), 50 digits: −2.9037135, −2.9037237, −2.9037242 hartree with 22, 50 and 95 functions. Seconds to minutes.
- *Correlated Gaussians* ([`GCL-EQ-109`](../../derivations/gausslet/gausslet-cc.md#gcl-eq-109)): He −2.9037178 with 60 functions in one minute; H2 at 1.4 bohr −1.1744729 with 150 functions in seven minutes, the last 70 seconds lowering it by $2\times10^{-7}$.
- All are upper values. Less $E_{\rm ref}$ of [G3](../../verification/gausslet-rhf.md#c-reference) the exact correlation energies are −42.0442 (He, 95 functions) and −40.8433 mEh (H2, 150 functions, still falling by about 0.0002 a minute when it was stopped).

<a id="answers"></a>
## Answers of the pilot

1. **Which energy.** CCSD in the active space plus the CCSD residual outside, taken as a ratio to the second-order remainder of G5. The numbers decide this clearly: 0.007 to 0.054 mEh is left with 60 to 100 orbitals, against 0.2 to 1.5 with the factor one and 0.013 to 0.9 with the ratio of two spaces. With the spaces and the inverse of the program it is 0.006 to 0.039 with 100. No fitted parameter enters the energy; the 6 % enter its uncertainty.
2. **How large a space.** `cc` takes about 200 orbitals in binary64, limited by its tensor. 100 are enough for all four; the plan takes 150 for Be, for a wider margin.
3. **Diagonal rule.** At most 0.03 mEh in CCSD of the active space at 0.5, and 0.007 from integrals with three and four virtual orbitals. Covered by the number of G5.
4. **Accuracy.** For He and H2 0.4 mEh against the exact energy is within reach with a wide margin ([whole way](#mf-pilot)). For Be and LiH CCSD of the gausslet basis is reached to a few hundredths; its distance from the limit can only be estimated from the second order until published limits are there.
5. **Reuse.** `cc` as it is, with $S=1$; a new program; no change in the main line. In `gausslet_mp2` the residual becomes an argument of the step.

## Choices and rejected alternatives

| Choice | Rejected, and why |
| --- | --- |
| Ratio from the residual of CCSD, times the remainder of G5 | *Factor one, a fixed factor, the ratio of two spaces:* [above](#forms-pilot). *The lowering by CCSD directly from random vectors:* 1.4 to 6 times the statistical error for the same vectors |
| CCSD in the active space by `cc` as it is | *CCSD in the whole basis:* possible only with reflections, so it is the test and not the method. *`cc` with a backend on the sites:* matrices $N\times N$ |
| Estimate of the rest as a fixed part of the correction | *Second step as in G5:* shows what the approximate inverse leaves, which is negligible here, and not the missing interaction. *Difference of two spaces:* for Be the results with 60 and 100 orbitals differ by 0.005 while 0.035 is missing |
| No multipliers | The derivative of the energy with [multipliers](../../formulation/cc/ccsd-multipliers.md) in the place of $\mathcal Q$ would change terms from the fourth order on, but M11 has not implemented them, and the [missing term](../../derivations/gausslet/gausslet-cc.md#gcl-eq-102) of third order would stay |
| No division by the norm of the pair function | such a common denominator would not give the sum of the energies for two separate systems |

*Part C*, 2026-12-31, before any of its numbers:

- *Ladder of the whole basis as a sum over [blocks](../../derivations/gausslet/gausslet-cc.md#gcl-eq-110).* The pilot built rows over all sites in batches; the sum over blocks needs only the matrices that are there anyway.
- *Time of the correlated Gaussians:* the plan has 20 minutes and three sets. Each set may go on until 3, 9 and 20 minutes, because without shares the second set could use all of it and there would be no last lowering.
- *Error function* by a Taylor series around nodes, since NumPy has none; the last energy is formed again with 30 digits and another error function.
- *After the [review](../../verification/gausslet-cc.md#part-c-review):* the time also ends the growth of a set. A set that is not reached gives no result instead of the energy of the one before, which would hide that the last lowering is missing.

<a id="papers"></a>
## Papers wished for

None is in the repository or was consulted; no identifier is given. None blocks parts A and B.

- Limits of the **CCSD correlation energy with all electrons for Be and for LiH at 3.015 bohr**, for example from explicitly correlated or numerical coupled cluster. The most useful ones: without them the basis error of these two is only estimated.
- **Exact nonrelativistic energies of He and of H2 at 1.4 bohr**: a published number beside the two own programs.
- A paper on the correction of coupled cluster for a finite basis by second-order energies and on why it overshoots: for comparison and proper credit, since such corrections are surely known.

<a id="open-questions"></a>
## Open questions

- That the error stays below 6 % of the correction is seen for four systems at one or two spacings, at most 3.4 % with the spaces of the program; [part C](../../verification/gausslet-cc.md#part-c-check-1) found 1.9 to 3.4 %, always too low. A system with a small gap may be worse.
- Be at 0.5 is 3.95 printed standard deviations from the method without noise, near the limit of check 1b. [What is known of it](../../verification/gausslet-cc.md#part-c-be) points to a $\sigma_f$ that 16 vectors estimate too small; one seed does not decide it.
- The distance of Be and LiH from the CCSD limit is still an estimate, 0.357 and 0.308 mEh, since no [published limit](#papers) was supplied.
- The rule in the whole space of CCSD was not computed with complete integrals, only in active spaces.
- $E_{(\mathrm T)}$ outside of the active space has no formula here.
- H2 has no second method for its exact energy, only a second start, also after part C.

<a id="owner-questions"></a>
## Questions to the owner

**Decision of the owner, 2026-12-30: all eight as recommended.** Each with the recommendation, which the documents follow.

1. **Scope.** *Recommended:* CCSD (coupled cluster with single and double excitations) for He, H2, Be and LiH, all electrons, in the whole gausslet basis. *Consequence:* for He and H2 this is the exact energy of two electrons, the strongest test the line can have now. *Otherwise* CCSD among about 100 selected orbitals only: two parts in place of three and no new equations, but 0.2 to 2 mEh are missing.
2. **What the selected orbitals miss.** *Recommended:* compute it by one step in the whole basis, with 16 random vectors (32 for H2) and 100 selected orbitals (150 for Be). No fitted number enters the energy. *Consequence:* the method leaves 0.006 to 0.04 mEh in the pilot; this is about half of part A. *Otherwise* add the missing part of the MP2 energy of G5 as it is: no new code, but 0.2 to 0.9 mEh too low.
3. **Uncertainty of that step.** *Recommended:* print 6 % of the correction as the estimate of what is still missing. The number comes from the pilot, which had at most 3.4 % with the settings of the plan; it is fixed now and not raised later. *Consequence:* part C tests it on all four systems at a coarse spacing; if one fails, no accuracy is claimed for this step for any of them. *Otherwise* no such estimate, and the results carry the random error only.
4. **Claims, limits, closing.** *Recommended:* limits of 0.2 mEh for the step, 0.4 for the simplified integrals and 0.4 for basis and box, on the correlation energy alone. He and H2 are compared with the exact energy; for Be and LiH the distance from the basis limit is only **estimated** from MP2, unless you supply [published values](#papers). And: G6 may be closed if one of these errors is failed or unresolved, with the narrower claim that the [table](../../verification/gausslet-cc.md#claim) states; you decide at the closure. *Consequence:* one bad row does not hold up the line, and its claim is smaller. *Otherwise* every row must be met: a failure then means new long runs with more orbitals or a finer basis before the closure.
5. **Triples, the (T) of CCSD(T).** *Recommended:* print them for Be and LiH among the selected orbitals, without a correction and without a claim on their limit. *Consequence:* almost free, because the existing module has them; about 0.06 (Be, with 100 orbitals) and 0.015 mEh (LiH) are missing by the pilot, and the record says so. *Otherwise* leave them out, or add a part for the triples outside.
6. **Program.** *Recommended:* a new one, `mahoqc-gausslet-cc`, that reads the output of `mahoqc-gausslet-mp2`. *Consequence:* a chain of three programs, also in one regression case. *Otherwise* a section in `mahoqc-gausslet-mp2`: one run less, but its random step of up to half an hour is repeated for every coupled-cluster run.
7. **Existing code.** *Recommended:* nothing of the main line changes; the module of G5 gets one more public function, and the results of its program stay equal in every bit, which is tested. *Consequence:* the step exists once. *Otherwise* a copy of about 300 lines in the new module.
8. **Start and time.** *Recommended:* part A after the closure of G5; the papers can come until part C. *Consequence:* by the times of G5 about 2 hours for A, 1.5 for B, 3 for C with 2 hours of long runs, and 1 for the closure, without your decisions and the CI. *Otherwise* the reference energies of part C can be made first, beside the closure of G5; nothing else is ready to start.

<a id="review"></a>
## Review

2026-12-30, once, Pi, GPT 6.3 Astra: residual, step and ratio confirmed by an own calculation with determinants; five major and ten minor findings, the major ones on the derivation of what is left out, the claims, check 1 and the singles. Judged and corrected the same day by Pi, Claude Opus 5.6. Changed were:

- the derivation of the [missing terms](../../derivations/gausslet/gausslet-cc.md#gcl-eq-102): an argument to third order in place of one with multipliers, checked on a random model with two occupied and six other orbitals (the remainder falls with the fourth power of the interaction); an exact formula for two electrons, which was wrong and not used, is gone;
- [check 1](../../verification/gausslet-cc.md#check-1), now apart for method and noise, with a further [pilot](#program-pilot); $f\Lambda_1$ in the share; one table of claims;
- the contract of the [singles outside](../../design/gausslet-cc.md#singles), paths, special cases, memory and times.

The equations that a program would compute are unchanged, and so are the 6 % and all limits of the shares.
