# Verification plan of G6: coupled cluster with gausslets

2026-12-30, accepted by the owner on 2026-12-30; reviewed once by AI and [corrected](../notes/gausslet/g6-gausslet-cc-notes.md#review). [Part A](#part-a-record) is implemented, [reviewed and corrected](#part-a-review). [Part B](#part-b-record) is implemented, [reviewed and corrected](#part-b-review). [Formulation](../formulation/gausslet/gausslet-cc.md), [derivations](../derivations/gausslet/gausslet-cc.md), [design](../design/gausslet-cc.md), [notes with the pilot](../notes/gausslet/g6-gausslet-cc-notes.md). Pilot numbers are planning numbers and no evidence.

*Not shown again:* operators, export and Hartree–Fock ([G2](gausslet-product.md) to [G4](gausslet-executable.md)); second-order energy, random signs, step and reference values $E^{(2)}_{\rm ref}$ ([G5](gausslet-mp2.md)); the equations and the solver of CCSD(T) ([M9](cc.md)).

<a id="oracles"></a>
## Independent checks

| Quantity | Checked by |
| --- | --- |
| CCSD of the active space | `cc::make_reference` after a new `scf::solve`; a dense Python program with its own equations; for two electrons the lowest eigenvalue of `ci` |
| $\mathcal Q^{ij}$, $\varrho_i$ on small sets | the residual [`CC-EQ-020`](../formulation/cc/cc.md#cc-eq-020), [`CC-EQ-019`](../formulation/cc/cc.md#cc-eq-019) with all functions of the set as orbitals and amplitudes filled up with zeros. This does not use [`GCL-EQ-003`](../formulation/gausslet/gausslet-cc.md#gcl-eq-003). Its four-index arrays exist only for **S8n** with 52 empty functions; on S1 to S4 (up to 3375 functions) single elements, with the interaction applied on the sites |
| $\Delta E_{\rm D}$, $\Delta E_{\rm S}$, $f$ | dense matrices of the same small set, direct inverse for the singles, all unit vectors in the place of random ones |
| $E_{\rm cc}$ on full systems | **CCSD of the whole gausslet basis** by [reflections](../derivations/gausslet/gausslet-mp2.md#gmp-eq-107), which has no active space, no step and no random vector. The pilot did this for all four |
| Whole way without a limit of the basis | `mahoqc-cc` with uncontracted Gaussians against the active space of **the same** Gaussians at the sites. It tests the active calculation only, not the correction. The virtual spaces are not identical, because each side projects against its own occupied orbitals |
| Basis limit of He and H2 | [two own programs](../derivations/gausslet/gausslet-cc.md#gcl-eq-107) for the exact energy, less $E_{\rm ref}$ of [G3](gausslet-rhf.md#c-reference) |

<a id="tests"></a>
## Tests on small sets

Sets S1 to S4 and S8n of [G5](gausslet-mp2.md#tests), one thread. For the residual S8n gets an active space with **at least two** orbitals, chosen without symmetry (G5 kept only one there), so that both pairs, the singles and the coupling of $F$ between active and other orbitals are not zero; the test fails if one of them is.

| Test | Limit | Types |
| --- | --- | --- |
| $E_{\rm act}$, amplitudes, $E_{(\mathrm T)}$ against the dense program and against `make_reference` | counted roundings, threshold of the solver; for `make_reference` also the relaxation of its new determinant, by the limit of G5. The dense program takes the orbitals of production, so no phase is free | all; `make_reference` not for S8n in binary32, as in G5 |
| Every element of $\mathcal Q^{ij}$ and $\varrho_i$ on S8n, and single ones on S1 to S4, for one and two occupied orbitals, from unit vectors; **converged** amplitudes, and arbitrary ones with $B^{ij}$ formed directly, because the short way of the derivation to $B^{ij}$ holds at convergence only; the module adds the residual and needs [no such exception](../design/gausslet-cc.md#implementation-a) | the same | all |
| $X^{\mathsf T}\mathcal QX=0$, $\mathcal Q^{ji}=(\mathcal Q^{ij})^{\mathsf T}$; $t=0$ gives $\Pi G\Pi-PG^{ij}P$ | the same | all |
| Exact $b,a$, $f$, $\Delta E_{\rm S}$, $E_{\rm cc}$ | the same | all; MPFR `long` |
| Singles outside: zero right-hand side; one iteration allowed; an occupied level put above the lowest empty one; right-hand side with a part in the occupied space | energy 0 without an iteration; the [failures](../design/gausslet-cc.md#singles) of the design; removed by the projection | all |
| $X$ = the whole empty space: $\mathcal Q=0$, no part outside; G5 with its **first** space whole, but a smaller active one: the exact $E^{(2)}$ enters | rounding | binary64 |
| 16 single random vectors against the dense matrices; same bits for one vector alone | rounding; exact | all |
| 256 estimates of $f$, each with 16 vectors and with lengths from 8 others, against $f$ from exact traces: scatter against $\sigma_f$; mean | 20 %; 4 standard deviations of the mean plus the [leading bias](../derivations/gausslet/gausslet-cc.md#gcl-eq-106) | binary64 |
| Two far He atoms, equal spaces, **exact traces**: twice the energy of one. With random vectors, or for unlike parts, this does not hold, because $f$ is one number for the molecule | rounding plus overlap | binary64 |
| Outputs of `mahoqc-gausslet-mp2` after the residual became an argument | equal bits | all |
| Every key, every refusal, replay, no file after a failure | as in [G5](gausslet-mp2.md#tests) | binary64; ranges by type |

**Mutations**, about 20: $y_i$ replaced by $c_i$ in the ladder, in $\zeta$, in $\varrho$; $\tilde\Pi$ by $\Pi$ on one side; $t_{ij}$ for $t_{ji}$ in the first and in each ring term; factors $\frac12$; $u$ for $t$; Coulomb factor 2 of $\tilde F$; $P\mathcal KP$ not removed; factor 2 of the singles; residual of the singles not formed anew at the end; $f$ inverted; $\theta$ of the wrong residual; different vectors for $q$ and $q'$; $E^{(2)}[X]$ of another space; energy of a document with another export.

<a id="long"></a>
## Measurements on full systems

Settings of [G5](gausslet-mp2.md#settings), binary64, all electrons: export at $\gamma_0=0.28$; functions, $M$, seed and vectors of G5; $M_{\rm act}=100$, for Be 150, because its share of the virtual space would be [near the limit](../notes/gausslet/g6-gausslet-cc-notes.md#mf-pilot) with 100; 8 vectors for $\theta$; for $f$ 16, for H2 32, because its [scatter](../notes/gausslet/g6-gausslet-cc-notes.md#ratio-pilot) is larger. *Not blind:* the pilot had nearly these settings, and its numbers were known when the limits were written.

| Quantity | How | Systems |
| --- | --- | --- |
| $E_{\rm cc}$, $\sigma_{\rm cc}$, $\Lambda_{\rm cc}$, $E_{(\mathrm T)}$ of the active space | the program | the four at 0.28 |
| CCSD of the whole basis | reflections | the four at 0.5; He at 0.35 |
| The same method without noise: $f$ from exact traces, in the active spaces of the program, with its sum of exponentials, times the exact remainder $E^{(2)}-E^{(2)}[X_{\rm act}]$ | reflections | the same five |
| The program | with the settings of 0.28 | the same five |
| Diagonal rule in $E_{\rm act}$, all integrals complete from the finer sites 0.28 | $M_{\rm act}=100$ at 0.5, Be 150 | the four |
| Same functions as `mahoqc-cc` | about 80 Gaussians, $\ell\le3$; LiH $\ell\le2$ | He, Be, LiH at 0.28 |
| $E_{(\mathrm T)}$ with 60, 100 and 200 active orbitals | the program | Be, LiH at 0.5 |
| Exact energies | functions of three distances for He; correlated Gaussians for He and H2 | He, H2 |

**Checks of the method**

<a id="check-1"></a>
1. *Whole basis.* What the method leaves and what the noise adds are judged apart, for the four at 0.5 and He at 0.35:
   - **1a, method:** the result without noise less $E^{\rm cc}$ is at most $\Lambda_{\rm cc}=0.06$ of what is added, with no allowance for noise. The 6 % are fixed now and stay, whatever comes out. The reflections are converged for this if the last change of the energy is at most 0.0005 mEh and the norm of the residual at most $2\times10^{-6}$; the smallest margin in the [pilot](../notes/gausslet/g6-gausslet-cc-notes.md#program-pilot) is about 0.006 mEh.
   - **1b, program:** $E_{\rm cc}$ of the program less the result without noise is at most $4\sigma_{\rm cc}+f\Lambda_1$, with $\Lambda_1$ of G5 at the same strength. Both must have the same $E^{(2)}[X_{\rm act}]$ and $E_{\rm act}$ within 0.001 mEh; otherwise the spaces differ and 1b is unresolved.
2. *Scatter:* $\sigma_{\rm cc}\le0.03$ mEh, for each system at 0.28.
3. *Same functions:* difference of the CCSD energies at most 0.02 mEh, of $E_{(\mathrm T)}$ at most 0.005.
4. *References of two electrons.* He: 50, 95 and 161 functions of three distances. Correlated Gaussians, He 60, 90, 135 and H2 100, 150, 225, one set containing the one before. After each step all functions are varied again until three rounds together lower the energy by less than $10^{-4}$ mEh; at most 20 minutes each. Two starts with different random numbers. The final energy is the quotient of the final vector, formed again with 30 digits; the condition of the overlap matrix is recorded. $u_{\rm ref}$ is the last lowering, plus the difference of the two starts, plus that of $E_{\rm ref}$ from [G3](gausslet-rhf.md#c-reference). Met if the two programs agree for He within 0.005 mEh **and** $u_{\rm ref}\le0.01$ mEh. If the gate for He fails, H2 is unresolved too. A small last lowering is no bound, and H2 has no second method: both are said with the result.

<a id="shares"></a>
**Shares** of the CCSD correlation energy at 0.28:

| Share | Judged number | Limit, mEh | Systems |
| --- | --- | --- | --- |
| Virtual space | $3\sigma_{\rm cc}+\Lambda_{\rm cc}+f\Lambda_1$ | 0.2 | the four |
| Diagonal rule | $\Delta_{\rm cc}$: the $\Delta_{\rm d}$ of [G5](gausslet-mp2.md#part-d-results) if $\lvert\delta_{\rm c}\rvert\le\lvert\delta_2\rvert$, else $\Delta_{\rm d}+\lvert\delta_{\rm c}\rvert$ | 0.4 | the four |
| Basis and box | $\lvert E_{\rm cc}-E^{\rm cc}_{\rm ref}\rvert+3\sigma_{\rm cc}+\Lambda_{\rm cc}+f\Lambda_1+\Delta_{\rm cc}+u_{\rm ref}+\lvert\delta_B\rvert+\lvert\delta_\ell\rvert$, the last two from G5 | 0.4 | He, H2 |
| the same, **estimated** | with $\lvert E^{(2)}_1-E^{(2)}_{\rm ref}\rvert+3\sigma_z+\Lambda_1$ in the place of the first term; $u_{\rm ref}$ is that of $E^{(2)}_{\rm ref}$ in G5 | reported against 0.4, never *met* | Be, LiH |

$\delta_{\rm c}$ and $\delta_2$ are the errors of the rule in $E_{\rm act}$ and in $E^{(2)}[X_{\rm act}]$ at 0.5 in the same active space.

- *Why $f\Lambda_1$ stands there.* $E_{\rm cc}$ contains $f(E^{(2)}_1-E^{(2)}[X_{\rm act}])$, and $E^{(2)}_1$ itself lacks up to $\Lambda_1$. The 6 % were found with the exact remainder and do not know of this. It is small, at most 0.004 mEh with the numbers of G5, and is taken in so that $\Lambda_{\rm cc}$ keeps one meaning.
- *What the diagonal share assumes.* The finer sites are a substitute for complete integrals, not those themselves. That the comparison in 100 (Be 150) orbitals at 0.5 holds for the whole space, and that the rule gets no worse from 0.35 to 0.28, is assumed and not measured. In the pilot the first condition held with 100 orbitals, but for Be not with 60 (0.0212 against 0.0201).
- *Why the second-order number can stand in the last row.* In He and H2 the net difference of CCSD from the limit was smaller than that of the second-order energy. The net difference can hide a larger error by its sign, so this supports the transfer to Be and LiH and does not prove it. If a [published CCSD limit](../notes/gausslet/g6-gausslet-cc-notes.md#papers) is supplied before part C, for the same geometry, all electrons, a nonrelativistic Hamiltonian with fixed nuclei, a closed-shell reference and a stated uncertainty, it takes the place of the estimate, with that uncertainty as $u_{\rm ref}$. By the pilot this row will be [near 0.4 for Be](../notes/gausslet/g6-gausslet-cc-notes.md#program-pilot).

<a id="claim"></a>
**What may be claimed**, for each system by itself. A share is *met*, *failed* or *unresolved*, and what depends on an unresolved one is unresolved. Nothing is claimed for other systems or settings.

| Claim | Needs | If something is missing |
| --- | --- | --- |
| *Energy of the active space:* $E_{\rm act}$, for Be and LiH $E_{(\mathrm T)}$, of the stated orbitals with the diagonal rule; nothing on their limits | the program ends without an error. Check 3 adds, for He, Be and LiH, the agreement with `mahoqc-cc` in the same functions | no number; without check 3 no agreement is claimed |
| *Share of the virtual space:* CCSD of the whole gausslet basis within it | 1a in **all five** cases; 1b for this system at 0.5, for He also at 0.35; check 2; checks 1 and 2 of G5 for this system | 1a missing: unresolved for all four, because then $\Lambda_{\rm cc}$ measures nothing. Another one missing: unresolved for this system. Reported is $E_{\rm act}$, beside it $E_{\rm cc}$ as a number without a share |
| *He, H2: the exact nonrelativistic correlation energy with fixed nuclei*, up to the shares. It agrees with own variational values within them; neither is exact | the row before, the diagonal share and check 4, all resolved; all three shares met | check 4 missing: the claim of the next row. A share failed: it is reported as failed, without this claim |
| *Be, LiH: the CCSD correlation energy of the gausslet basis* up to the first two shares, and beside it an estimate of its distance from the limit | both shares resolved and met; for the estimate also $E^{(2)}_{\rm ref}$ of G5 resolved | the rows above; no estimate |

The total energy is reported beside it with the shares of Hartree–Fock from G3, without a limit. No limit, no setting and not the 6 % are changed after a run. Whether G6 may be closed with a narrower claim is [question 4](../notes/gausslet/g6-gausslet-cc-notes.md#owner-questions).

<a id="parts"></a>
## Parts, order and time

| | A: library | B: program | C: references, measurements, closure |
| --- | --- | --- | --- |
| Kind ([rule 8](#kinds)) | library, full QA | program, full QA | measurement and documents: independent method, one review, few mutations |
| Content | module `gausslet_cc`; the residual as an argument in `gausslet_mp2`; dense program, symbolic program | `mahoqc-gausslet-cc`, `io`, manual, schema, regression cases in `G000006`, samples | own references for two electrons, CCSD of the whole basis and the method without noise, shares; exit review |
| Small cases before the review | S1 to S4, S8n in all types; He at 0.5 against a private whole-basis script of part A, which part C then makes a program of the repository | keys, errors, replay | each script on He at 0.5 |
| Long runs after it | LiH at 0.28 with four vectors: time, memory | none | the [table](#long), once |
| Accepted if | tests within their limits; check 1 for He at 0.5, method and program | every key tested; bits equal to the module; outputs of other programs unchanged | table filled, each share judged |
| Mutations | about 12 | about 5 | 3 |
| **Estimated time** | **about 2 h** | **about 1 h 30 min** | **about 3 h, then the closure 1 h** |
| of it long runs, up to 14 threads | 25 min, beside other work | – | 2 h |

*Basis of the estimate:* AI agents do the parts, and the times are theirs; the parts of G5 took 70 to 100 minutes each and its long runs 44 minutes. Part A has more new equations than any of them. Long runs of C, from times of the pilot:

| Runs | Basis | Time | Threads |
| --- | --- | --- | --- |
| At 0.28, `mahoqc-gausslet-mp2` with active space and integrals, then `mahoqc-gausslet-cc` | part D of G5, plus 5253 actions, for Be 11628, whose products of 11628 pairs were not timed; [cost](../design/gausslet-cc.md#cost) | one after the other: LiH 37 + 51, Be 30 to 40 + 46, H2 9 + 43, He 6 + 17 min | 4, one for each system |
| CCSD of the whole basis, five cases | pilot: 1, 1, 5, 37 and 5 min | 50 min | 7 |
| The method without noise, five cases | [pilot](../notes/gausslet/g6-gausslet-cc-notes.md#program-pilot): 0.2, 0.5, 2, 8 and 2 min | 15 min | 7, after the row above |
| Complete integrals from finer sites | pilot: 5 to 14 min each; Be with 150 orbitals 2.2 times its 8 | 45 min | 7, after the row above |
| The program at 0.5 and He at 0.35 | the first row times about 0.1, He 0.5 | 30 min, side by side 15 | 3 |
| Same functions, three systems | pilot 21 min with 7 threads; the program without random vectors | 20 min | 3, after the row above |
| Triples with 60, 100 and 200 orbitals | 20503 actions for 200; back end of `cc` not timed there | about 15 min for each system | 2, after the row above |
| References for two electrons, two starts | pilot: 7 min for H2 with 150 functions and one start | at most 20 min each | 3, in the end |

*Together about 2 hours* with 14 threads; the row with 7 threads decides. That is half an hour more than the first draft had, by the runs without noise, the program at 0.5 and Be with 150 orbitals. The longest single run is 51 minutes. A run without a pilot of its own (Be with 150 orbitals, triples with 200) has the number of the table as its baseline and is one of the first to start.

*Memory,* at most 60 GB together: whole basis and method without noise 14 GB for LiH, complete integrals 14 GB, `mahoqc-gausslet-cc` 16 GB with 200 orbitals, 5 GB with 150, 1.5 GB with 100. The two runs with 200 orbitals are not started together. The memory limits of both programs are [set](../design/gausslet-cc.md#program) for them. The exports of G5 can be used again if their digests are those of the record; its energies must come out again with the same seed.

Not contained: waiting for the owner, the CI, papers.

*Stop rule.* If a part takes twice its estimate or a long run three times its pilot, work stops and the owner is asked. It also stops if check 1 fails for He in part A: program, whole-basis script, noise and method are then looked at in this order, and no limit is changed.

<a id="kinds"></a>
Order A, B, C. The reference programs of C depend on nothing and can run beside A. Rules of the gausslet line since 2026-12-29: a part that changes library or program has a full review and mutations, one that only measures has an independent method, one review and few mutations; long runs once, after the review.

<a id="part-a-record"></a>
## Part A: record

2026-12-30, implementation by Pi, Claude Opus 5.6; [review and correction](#part-a-review) on 2026-12-31. The numbers are those after the correction. Base `9b62eb2`, GCC 15.2, one thread for each test, shared host. No file of the main line, of `cc` or of G0 to G4 changed. In `gausslet_mp2` changed the [entry](../design/gausslet-cc.md#implementation-a) in `remainder.hpp`, and the probe of its tests moved into a header that both probes use.

| File | Content |
| --- | --- |
| [`gausslet_cc`](../../modules/gausslet_cc) | [module](../design/gausslet-cc.md#implementation-a): active solution, residual in the whole basis, singles, ratio and energy |
| [`cc_gausslet.py`](../../tools/symbolic/cc_gausslet.py) | dense program and tests, standard library, 64 bits more than the type |
| [`verify_gausslet_cc.py`](../../tools/symbolic/verify_gausslet_cc.py) | [`GCL-EQ-104`](../derivations/gausslet/gausslet-cc.md#gcl-eq-104), the ladder in [`GCL-EQ-105`](../derivations/gausslet/gausslet-cc.md#gcl-eq-105), [`GCL-EQ-106`](../derivations/gausslet/gausslet-cc.md#gcl-eq-106) to [`GCL-EQ-109`](../derivations/gausslet/gausslet-cc.md#gcl-eq-109) in exact algebra; [`GCL-EQ-102`](../derivations/gausslet/gausslet-cc.md#gcl-eq-102) numerically |

*Independence.* CCSD(T) of the dense program is that of spin orbitals, [`CC-EQ-008`](../formulation/cc/cc.md#cc-eq-008) to [`CC-EQ-011`](../formulation/cc/cc.md#cc-eq-011), [`CC-EQ-028`](../formulation/cc/cc.md#cc-eq-028) and [`CC-EQ-029`](../formulation/cc/cc.md#cc-eq-029), with a plain iteration; `cc` solves the closed-shell form. The residual outside is [`CC-EQ-019`](../formulation/cc/cc.md#cc-eq-019) to [`CC-EQ-021`](../formulation/cc/cc.md#cc-eq-021) with four-index integrals and amplitudes that are zero outside, and does not use [`GCL-EQ-003`](../formulation/gausslet/gausslet-cc.md#gcl-eq-003). The step is that of the dense program of G5, the singles come from an elimination in the whole empty space. *Shared:* arrays, orbitals and active functions of production, taken as exact numbers; the tests of G5 judge them.

*Sets.* S8n with four and S3w with three Gaussians **off all symmetric places**, beside the one centred function that each set has, so five and four active orbitals; so that both pairs, the singles and the coupling of $F$ are not zero, which is tested. *Limits:* the absolute terms of each element times the count of the roundings of G5; for energies and amplitudes the residual that the solver leaves over the gap.

**Results of the dense program**, energies in mEh, binary64; exact traces, so no random vector and no output of `coupled_energy`. $E_{\rm act}$, $\Delta E_{\rm S}$, $b$, $a$ and $f$ of the module agree within the limits. Binary128 and MPFR agree in all digits, binary32, whose arrays have another goal, within 0.0008.

| Set, active orbitals | $E_{\rm act}$ | $E^{(2)}-E^{(2)}[X]$ | $f$ | $\Delta E_{\rm S}$ | $E_{\rm cc}$ |
| --- | --- | --- | --- | --- | --- |
| S3w, 4 | −15.607055 | −28.907490 | 1.057330 | −0.018628 | −46.190432 |
| S8n, 5 | −22.278240 | −120.947531 | 0.995850 | −0.000926 | −142.724784 |

These spaces are poor on purpose. The module itself, with 20 active orbitals of S3w and 64 random vectors: −52.7400 ± 0.0006 against −52.7408 of CCSD with **all** 44 orbitals; the active space alone has −52.7116.

- *CCSD(T)*, S1 to S4 and S8n, 9, 8, 6, 4 and 5 active orbitals, against the dense program and `cc::make_reference` after `scf::solve`: within the limits. The second way is compared by its energies and triples, not by its amplitudes, because its orbitals are others. The energies are also formed again from the amplitudes of production, with the rounding of the sums alone. S4: $E_{(\rm T)}=-0.009897$.
- *Residual:* every element of $\mathcal Q^{ij}$ for all ordered pairs and of $\varrho_i$, for the solution, for arbitrary amplitudes and for none, where it is $\Pi G^{ij}\Pi-PG^{ij}P$; no part inside of $X$. On S1 to S4 elements of $\mathcal Q^{ij}$ and $\varrho_i$ at two sites, projected out of the active space, for the solution and with one random vector on the right; no arbitrary amplitudes there. Largest shares of the limits: 0.001 for elements; for $b$ and $a$ of each pair and spin 0.0004 with the residual of CCSD and 0.01 with that of the second order; 0.1 for amplitudes.
- *Random path:* 8 vectors for the lengths and 8 for the ratio against the dense matrices, for both residuals; the same bits for a vector alone; lengths, $f$, $\sigma_f$, $\sigma_{\rm cc}$ and $\Lambda_{\rm cc}$ formed again, the sums also from the printed parts with the rounding of a few operations.
- *Statistics*, S8n, 256 results with 16 vectors: mean 0.99578 for $f=0.99585$; deviation of one result 0.00076 from the scatter, 0.00079 printed.
- *Two He atoms 100 bohr apart*, exact traces: $E_{\rm act}$, $\Delta E_{\rm S}$ and the sum with the step differ from twice one atom by at most $5\times10^{-8}$ of the energy, $b$ and $a$ by $2\times10^{-6}$. Limit $10^{-5}$, that of G5.
- *Special cases and failures:* the whole empty space active, the first space whole with an exact $E^{(2)}$, no vectors, no $E^{(2)}$; singles without a right-hand side, with one iteration, with a part in the occupied space, with an occupied level above an empty one; CCSD without convergence or memory; spoiled $B^{ij}$, integrals in another order, of another sign, of another shape or of a larger space; active orbitals in another order, with another sign than the solution, or not orthogonal to the occupied ones; a right-hand side in the occupied space, alone and 100 times larger than the rest; a solution of the singles that is not that of the iteration; $\bar q'$ lost in its scatter; frozen core. Planned bytes hold.
- *`mahoqc-gausslet-mp2`* before and after the change, all inputs of `regressions/G000005` and `samples/G000005` in every type that they have: results and files equal in every bit.

<a id="part-a-he"></a>
**Check 1 for He at 0.5**, 6859 functions, first space 158, 99 active orbitals, seed 1, vectors of the [plan](#long); energies in mEh:

| | $E_{\rm act}$ | $f$ | $E_{\rm cc}$ |
| --- | --- | --- | --- |
| Whole basis, reflections | – | – | −41.877229 |
| Method without noise | −41.636733 | 0.55502 | −41.883381 |
| Module, $E^{(2)}_1$ with 128 vectors, $f$ with 16 | −41.636732 | 0.55554 ± 0.00228 | −41.885050 ± 0.001670 |

*1a:* −0.0062 with 0.0148 allowed, 2.5 % of what is added: **met**. *1b:* −0.0017, −1.0 standard deviations: **met**. The first two rows are recorded values from private scripts of the pilot with NumPy (last change of the energy below $10^{-6}$ mEh); part C makes them programs of the repository.

**LiH at 0.28, once with the reviewed module**, 127756 functions, first space 250, 100 active orbitals, 8 vectors for the lengths and only 4 for $f$, one thread, shared host. It measures the cost and is no judged result; part C has 16 vectors.

| Quantity | Value, mEh |
| --- | --- |
| $E^{(2)}$ of the first space | −71.742618, all digits of [G5](gausslet-mp2.md#part-d-results) |
| $E_{\rm act}$; $\Delta E_{\rm S}$; $E_{(\rm T)}$ | −81.403940; −0.004294; −0.159606 |
| $f$ | 0.59711 ± 0.00727 |
| $E_{\rm cc}$; $\Lambda_{\rm cc}$ | −82.975983 ± 0.019612; 0.094 |

The [pilot](../notes/gausslet/g6-gausslet-cc-notes.md#mf-pilot) had −83.0186 with $f=0.613\pm0.005$ from 7 other vectors. The difference of 0.043 is 1.8 combined standard deviations; four vectors know their own deviation only roughly.

*Cost:* 46 minutes: functions 34 s, space with both cuts 4 minutes, integrals and CCSD(T) 12 minutes, preparation, singles and 12 vectors 29 minutes, so about 142 s for a vector. $8+16$ vectors take about 57 minutes for the last step, against 51 of the [cost](../design/gausslet-cc.md#cost). At most 1.45 GiB.

**Mutations**, private copies, binary64, 17, of which 16 were found:

| Change | Found by |
| --- | --- |
| $c_i$ for $y_i$ in the ladder; $\Pi$ for $\tilde\Pi$ on one side; $t_{ij}$ for $t_{ji}$ in the Fock and in the second ring term; factor $\frac12$ of a ring term; factor 2 of $\tilde F$; $u_{kj}$ for $u_{jk}$; $P\mathcal KP$ not removed | elements of $\mathcal Q$, S8n |
| Residual of `cc` missing in $B^{ij}$ | arbitrary amplitudes |
| Factor 2 of the singles; right-hand side not projected | energy of the singles; special cases |
| $f$ inverted; $\theta$ of the other residual; vectors of the lengths used again; $\sigma_z$ without $f$ | ratio, means, refusal, $\sigma_{\rm cc}$ |
| $E_{(\rm T)}$ wrong by 1 % | S4 |
| Residual of the singles not formed anew at the end | *survived;* found since the [correction](#part-a-review) |

**Tests:** label `G6`. The 15 default ones take at most 13 s: S3, S8n, S3w and the special cases in binary32 and 64, the statistics, the symbolic program, the boundaries. `long`: S1, S2 and S4 (up to 45 s), binary128 (12 to 245 s), MPFR (60 to 222 s), far atoms, He (3 minutes). The times are those with other work on the host. MPFR has no registered S1, S2 and S4, which take more than five minutes there. Run once by hand, they passed: S1 after the correction (6 minutes), S2 and S4 before the review (9 and 12 minutes).

<a id="part-a-review"></a>
**Review and correction**, 2026-12-31. Review by Pi, GPT 6.3 Astra, with an own calculation of all quantities of S3w and S8n from dense site matrices, solved and arbitrary amplitudes: no wrong factor and no wrong orientation. By injected faults it saw the seven refusals for lengths, denominator and ratio that are not positive; no registered test provokes them. It found four major and six minor points; Pi, Claude Opus 5.6, judged and corrected them. No equation, no order of vectors, no sign and no limit of the plan changed, and the numbers above are the same in all printed digits.

| Point | Correction |
| --- | --- |
| Second-order energy of the same space with one sign turned was accepted: S3w, $f$ 1.023 for 1.054 | `coupled_energy` forms it from its own space |
| Active orbitals in another order were accepted, so the lowest level and the scale could be wrong | refused by `given_space`, degenerate levels excepted |
| Arrays that are not square or too short were read beyond their end; a larger space was unpacked past the limit of the memory | shapes are compared before anything is read or allocated |
| Occupied orbitals of another reference were accepted | orthogonality measured where a space enters |
| Single integrals compared could be one and the same | up to eight different ones, first and last included; others stay unseen |
| Singles in binary32 failed for a column in the occupied space | projected twice; what is only rounding has no energy and counts as an error |
| Limits in binary32 above the size of small parts | comparisons with the numbers of production, see above |
| Found by the CI afterwards, on another processor: energy of the singles against the elimination, S8n in binary32, 1.13 of the limit | the elimination kept the part of the right-hand side in the occupied space, which gives no energy and changes with the BLAS kernel: now projected. Without it the error estimate of the library was still too small, by a factor of up to 2.2 in the cases looked at, because it had no rounding: [corrected](../design/gausslet-cc.md#singles), and now itself the limit. No energy changed |

*Eight more mutations*, binary32 and 64, all found: singles lost in the sum, triples wrong by 5 % and $\sigma_f$ with a wrong factor, each in binary32; overlap, order of the levels, new residual of the singles and columns of $h$ not checked; only one projection.

**Final runs**, 2026-12-31, on this text merged with M11 parts B to D of the main line, which change `cc`: Release, G6 with all its long tests, the default tests of G5 and `cc` and the regression cases of the gausslet line, four BLAS threads for the default tests; address and undefined-behaviour sanitizers, the default sets of G6 in binary32 and 64. All passed; one comparison of reference programs of G5 was skipped, because the image has no NumPy.

**Not covered:** $\hat f\le0$ and lengths that are not positive as registered tests; $\varrho_i$ and $\mathcal Q^{ij}$ for arbitrary amplitudes on S1 to S4; more than two occupied orbitals; a second full system judged against the whole basis (part C).

<a id="part-b-record"></a>
## Part B: record

2026-12-31, implementation by Pi, Claude Opus 5.6; [review and correction](#part-b-review) on the same day. The numbers are those after the correction. Base `728852e`, GCC 15.2, Release, one thread for each test, shared host. No number of a module changed but the error estimate of the singles; `Reference` of `gausslet_mp2` got a [second way](../design/gausslet-cc.md#implementation-b) for a given rotation; `io` got the name of the section.

| File | Content |
| --- | --- |
| [`apps/gausslet_cc`](../../apps/gausslet_cc/main.cpp) | [program](../design/gausslet-cc.md#implementation-b): keys, reader of the active space, planned bytes, results |
| [`gausslet_reference.hpp`](../../apps/common/gausslet_reference.hpp) | reader of G5, divided so that both programs share its parts |
| [`test_gausslet_cc.py`](../../apps/gausslet_cc/tests/test_gausslet_cc.py) | the program as a process |
| [`gausslet_cc_checks.py`](../../tools/mahoqc_regression/gausslet_cc_checks.py) | [checks of the harness](../design/regression-harness.md#gausslet-cc-checks); cases with [three programs](../design/regression-harness.md#two-programs) |

**Results.**

- *Bits.* S9, S3 and S8n in all four types, S1, S2 and S4 in binary32 and binary64: energies and their parts, ratio, lengths, lowerings, deviations, `left`, singles with iterations and residuals, diagnostic, last residual and triples have the bits of the module, by the probe of part A from the same reference; 27 to 31 numbers for each set. S4 and S8n have two occupied orbitals and triples. The probe gets the second-order energy of the whole basis from the document of G5.
- *The four cases* of the [design](../design/gausslet-cc.md#program) on S9, 26 empty orbitals, in all types, also bit for bit: with a step, once without its second step; the whole empty space first and a smaller active one; the whole space active; no step. And no vectors for the ratio.
- *Documents.* 23 changed documents; one bit, a missing end and a missing file for six arrays of both runs; another run of the reference, the same one with one byte more, none; four texts or files that are no such document; a frozen core, no integrals and another scalar type by real runs; another place and another charge. Each is refused with kind, place, reason and the list of the files accepted before.
- *Numbers with right digests:* another sign of an active orbital, one that is not normalized, a rotation of another sign and one that is not orthogonal, one changed element of $h$, the first and the last two-electron integral by $10^{-3}$, the recorded $E^{(2)}[X_{\rm act}]$ by $10^{-9}$ hartree.
- *Occupied orbitals.* Two He atoms 100 bohr apart, whose occupied levels are equal to $10^{-12}$: rotation and integrals of the file turned by an angle, and turned and exchanged, give the same energies to $10^{-16}$ hartree. The same change is refused for S8n, whose levels differ.
- *Keys.* The echo of the shortest and of a complete input; required, unknown and wrong keys; limits from both sides; refused sections.
- *Errors.* Open shell, no electrons, plans above the limit from both sides, no convergence, a quotient lost in its scatter, output directory. Both warnings, the second one with one orbital outside. No file is left by any run.
- *Replay.* Two relative paths, each from its own document, and a geometry from an XYZ file: the echo gives the same document outside `run`. Another seed changes the ratio only.
- *Existing programs.* `mahoqc-gausslet-scf` and `mahoqc-gausslet-mp2` before and after, all their inputs in regressions and samples up to binary128: 24 chains with 151 files, equal documents outside `run`, version and the digest of the reference document, which contains its times, and equal files.
- *Kernels.* The cases below with five kernels of OpenBLAS: the largest change of a compared number of `mahoqc-gausslet-cc` is $4.3\times10^{-14}$ hartree in binary64 and $4.5\times10^{-6}$ in binary32, for tolerances of at least $1.5\times10^{-10}$ and $8.6\times10^{-4}$.

**Mutations**, private copies, binary64, 8, all found:

| Change | Found by |
| --- | --- |
| Digest of the reference not compared; frozen core not refused; rotation (that test is [replaced](#part-b-review)), recorded second-order energy or integrals not compared | `space` |
| Energy of the first space for that of the whole basis; its deviation lost | `direct` |
| Whole first space taken for one without a step | `cases` |

**Tests:** label `G6`, names `gausslet-cc-program-*`: 27, all passed with 16 processes. The 20 default ones take at most 8 s. `long` are the others in binary128 (17 to 35 s) and MPFR (24 to 166 s).

**Not covered.** A full system through the program, so also its time and memory there (part C); planned bytes against bytes in use for the whole program, only for the parts of the module.

<a id="part-b-review"></a>
**Review and correction**, 2026-12-31. Review by Pi, GPT 6.3 Astra, with an own calculation of the two-electron energy and of all sums from the files; judged and corrected by Pi, Claude Opus 5.6. One major and six minor points, all taken up; no energy of a case changed.

| Point | Correction |
| --- | --- |
| *Major:* two far He atoms with the files of one BLAS kernel were refused with another one, because the occupied orbitals were made canonical again | the rotation of the file is tested and used; the comparison within $\frac18$ and the advice to repeat the run are gone |
| The statement of the packing was not read | compared before the integrals |
| Digest and content of the reference came from two readings | one reading |
| Manual: choice of the spaces; missing conditions of failures | corrected, added |
| The harness tested only the last link of a chain before a run | every link |
| A tolerance larger than the singles outside | the harness requires their sign |

*Six kernels of OpenBLAS* (Haswell, Zen, Sandybridge, Nehalem, Prescott, Core2) on the final code: the default tests of G6 in binary32 and binary64 pass with each. The largest share of a limit is 0.2, in sums of printed parts with the rounding of a few operations. The cases below reach 0.06 of their tolerances. The far atoms of the review, with files of Haswell, give the same energy with all six to $10^{-16}$ hartree.
*Mutations*, 8, all found: rounding left out of the error of the singles; rotation of the file not used, not tested for orthogonality, or not for the diagonal; `order` or digest not compared; sign of the singles and links of a chain not tested.

<a id="regressions"></a>
## Regressions and samples

[`regressions/G000006/`](../../regressions/G000006/README.md): two cases of `mahoqc-gausslet-mp2` that write active spaces, and four of `mahoqc-gausslet-cc`: He small in binary32 and binary64, Be with triples, He on few sites in binary64, binary128 and MPFR, one refused input. The correlation energies are of first order in the residual of the determinant, so every energy has the tolerance $4(s+\|\mathcal R\|)$ of G5, from the case of the determinant. He on few sites does not run in binary32, for the reason of [G5](gausslet-mp2.md#regressions).
The singles outside are smaller than this tolerance in `gausslet-cc-he-small`; that they are not lost is seen by the [sign](../design/regression-harness.md#gausslet-cc-checks) and by the tests of the program, not by the comparison.
Samples: `gausslet-he-cc`, `gausslet-lih-cc`, both in coarse bases.

<a id="exit-criteria"></a>
## Exit criteria

| Criterion of the [ROADMAP](../../ROADMAP.md#exit-criteria) | For G6 |
| --- | --- |
| 1 | published limits with verified metadata, or a recorded statement that none was supplied |
| 2 | [formulation](../formulation/gausslet/gausslet-cc.md) and [derivations](../derivations/gausslet/gausslet-cc.md), prefix `GCL`; program of part A: the fourth power of the remainder in [`GCL-EQ-102`](../derivations/gausslet/gausslet-cc.md#gcl-eq-102) on a small model, numerical; symbolic for [`GCL-EQ-104`](../derivations/gausslet/gausslet-cc.md#gcl-eq-104) and [`GCL-EQ-107`](../derivations/gausslet/gausslet-cc.md#gcl-eq-107) to [`GCL-EQ-109`](../derivations/gausslet/gausslet-cc.md#gcl-eq-109) |
| 3 | [design](../design/gausslet-cc.md) |
| 4 | module and program in every scalar type on small sets |
| 5 | records of A to C here; every share judged as met, failed, unresolved or, for the basis of Be and LiH, estimated |
| 6 | cases of `regressions/G000006/` and of every earlier milestone |
| 7 | [derivation map](../provenance/derivation-map.md) |
| 8 | page of the program, whole manual read against the code |
| *Also* | CI for each part, long checks and one exit review at the closure, acceptance by the owner |

*Not covered by G6:* open shells, a frozen core, gradients, triples outside of the active space, charges above 4, more than two nuclei, nuclei off the sites.
