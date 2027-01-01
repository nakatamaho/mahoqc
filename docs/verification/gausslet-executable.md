# Verification plan of G4: executable and export

2026-12-29, accepted by the owner the same day with the [nine recommendations](../notes/gausslet/g4-executable-notes.md#owner-questions); no review by a second agent, since it changes documents only. AI assistance: Pi, Claude Opus 5.6. [Part A](#part-a-record) is implemented, reviewed and corrected once; [part B](#part-b-record) is implemented, reviewed and corrected once; [part C](#part-c-record) is reviewed, corrected and measured once: every limit is met. The [exit review](#exit-review) and its corrections are done. The owner accepted G4 on 2026-12-30 ([exit criteria](#exit-criteria)). [Design](../design/gausslet-executable.md), [notes with the pilot](../notes/gausslet/g4-executable-notes.md).

The science of the program was verified in [G1](gausslet-integrals.md), [G2](gausslet-product.md) and [G3](gausslet-rhf.md) and is not measured again. New are the way of the numbers from the input to the modules and from there into files, the line data, and the [precision](#precision-chain) of a whole calculation.

<a id="oracles"></a>
## Independent checks

| Object | Check | What it shares with the program |
| --- | --- | --- |
| Export and energy | A Python reader without MahoQC code or packages reads the document and the files of a small set, forms $h$ by [`GPB-EQ-004`](../formulation/gausslet/product-basis.md#gpb-eq-004) and $\mathcal V$ by [`GPB-EQ-006`](../formulation/gausslet/product-basis.md#gpb-eq-006) as dense matrices with exact fractions, and from them the energy [`GRH-EQ-002`](../formulation/gausslet/gausslet-rhf.md#grh-eq-002) and the residual [`GRH-EQ-005`](../formulation/gausslet/gausslet-rhf.md#grh-eq-005) of the exported orbitals | the files |
| Line data | Made again by the MPFR preparation of G0; row of the metric by the integer checker of G0 | bank |
| Full systems | Energies of the [record of G3](gausslet-rhf.md#e-shares), which came through another program with other input | modules |
| Reader | Given faults in each group of the format | – |

<a id="tests"></a>
## Tests

Small sets, one thread. *S1*: He, $\gamma_0=0.6$, $B=4$, sum ($10^{-3}$, 40, 200) with 18 terms, 1331 functions. *S2*: H2 at 1.4 bohr with the same settings, `both`, 1701 functions. *S3*: He on $5^3$ sites, so that a dense matrix has 125 rows. *S4*: Be as S1, two orbitals, 3375 functions. Part A added *S5*, H2 on $5^3$ sites (two sets of arrays of equal size, two projections), *S6*, Be on $5^3$ sites, and *S7*, Li$^+$ on $5^3$ sites; S3 and S5 to S7 have a sum of 5 terms. Their energies have no physical meaning.

| Test | Limit | Types |
| --- | --- | --- |
| Write, read, rebuild: every number of `HamiltonianData`, S1 to S4 with and without dense matrices ([departure](#dense-departure): dense for at most 125 functions) | equal in every bit | all |
| Python oracle on S3, for S1 one action each of $h$ and $\mathcal V$ on the orbitals | the [counts](../design/gausslet-rhf.md#rounding) of the roundings times the positive sums, formed by the oracle | all; MPFR `long` |
| Reader against faults: other version, name, type, shape, order of a matrix, sign, one bit in a file, missing file, exchanged files of two sets, line of another precision, a site moved by ten radii, also at $2^{21}$ bohr, weight ratio | refused, with the reason that belongs to it | all, one fault each |
| Export made on the development host and stored (S3, binary64) read on another processor | accepted | binary64 |
| Line data: digests; made again | equal numbers | 53, 113, 256 bits |
| Every key: default in the echo, limits from both sides, unknown and missing keys, every row of the [table of errors](../design/gausslet-executable.md#messages) with kind and location | exact | binary64; ranges by type in all |
| Refusals by size and memory come before any integral | time and largest allocation | binary64 |
| Program against direct calls of the modules with the same request, S1, S2, S4 (part B: also S3, S8, S9) | equal in every bit | all |
| Replay from the echoed input | equal document outside `run`, equal files | binary64 |
| Failures: `stalled`, `limit_reached`, directory not writable | status 1, no new file, old files unchanged | binary64 |
| Precision on S1 and S3: threshold $e^{3/8}$, for limit 5 $2\times10^{-17}$ | [below](#precision-chain) | all; MPFR `long` |

Default tests at most 15 s in every build in which they are default, `long` ones as in [G3](gausslet-rhf.md#parts). S1 takes 2 s and S2 4 s in binary64, S1 30 s in binary128 (*pilot*, Release, loaded host).

<a id="dense-departure"></a>
**Departure from the plan**, *accepted by the owner on 2026-12-30.* Dense matrices were written, read and rebuilt for sets of at most 125 functions: S3 and S5 to S7 in part A, S3, S8 and S9 in part B, but not S1, S2 and S4.
*Reason:* two dense matrices of S1 (1331 functions) have 28 MB in binary64 and about 0.3 GB as text in MPFR, those of S4 (3375 functions) 182 MB and near 2 GB, and the independent reader forms each element with exact fractions. The code of the dense matrices is the same for every size, and the small sets have one and two sets of arrays, one and two projections, and axes of different length. *Not covered by it:* a fault that needs more than 125 functions, for example an index that overflows. No large run was added.

**Mutations**, about 20 in all, among them: weights divided in the exported $P$; axes of different sets exchanged; $n_x$ and $n_z$ exchanged in the order; $E_{\rm nuc}$ added to `one_electron`; exponent and projection exchanged in the shape; record type written as array type in binary32; orbitals transposed; $\epsilon_{ab}$ for $\epsilon_{ba}$; geometry in angstrom used for lengths of `gausslet`; $f_{\rm c}$ ignored; `more_sites` lost; threshold in another type rounded through binary64; line data of 53 bits for binary128; $u_E$ without one field; file published before a failed check.

<a id="part-a-record"></a>
## Part A: record

2026-12-29, implementation by Pi, Claude Opus 5.6; review 2026-12-30 by Pi, GPT 6.3 Astra; judgement and [correction](#part-a-correction) by Pi, Claude Opus 5.6. Base `304684f`, GCC 15.2, Release, one thread for each test, shared host with a load near 35. No module of G0 to G3 changed.

| File | Content |
| --- | --- |
| [`gausslet_line.hpp`](../../apps/common/gausslet_line.hpp), [`gausslet_data.hpp`](../../apps/common/gausslet_data.hpp) | line from the data; writer and reader |
| [data](../../modules/gausslet/data/README.md), [converter](../../tools/convert-gausslet-line.py), [check](../../tools/check-gausslet-line.py) | line data with record |
| [`read_gausslet.py`](../../tools/symbolic/read_gausslet.py) | independent reader: standard library only, exact fractions |
| [`test_gausslet_data.cpp`](../../apps/common/tests/test_gausslet_data.cpp), [`test_gausslet_data.py`](../../apps/common/tests/test_gausslet_data.py) | probe; processes and faults |

**Results.**

- *Round trip*, S1 to S6 in all four types, with and without [dense matrices](#dense-departure) (these for at most 125 functions only), and one-body data alone (not prepared, refused with a text beyond ASCII, a nucleus at $2^{21}$ bohr): every member returns in every bit, the actions of $h$ and $\mathcal V$ on the orbitals and the energy from the rebuilt factors too. The comparison takes the types apart into all their members and does not compile when one is added.
- *Names.* The document is compared with a second list of names in the test. The six budgets of the line are equal numbers, so an exchange among them would not be seen.
- *Independent reader*, S1, S2, S3, S5, S6 in all four types and S7 in binary32 and 64: actions, parts of the energy, Fock matrix, residual and dense matrices within the counted roundings.

Largest shares of the limits over these sets:

| | binary32 | binary64 | binary128 | MPFR, 256 bits |
| --- | --- | --- | --- | --- |
| Action of $h$ | 0.008 | 0.006 | 0.012 | 0.010 |
| Action of $\mathcal V$ | 0.08 | 0.09 | 0.14 | 0.10 |
| Energy | 0.0016 | 0.0005 | 0.0002 | 0.0002 |
| Largest part of the energy | 0.05 | 0.06 | 0.03 | 0.03 |
| Fock matrix among the orbitals | 0.0008 | 0.0007 | 0.0005 | 0.0007 |
| Norm of the residual | 0.00005 | 0.00001 | 0.00007 | 0.00005 |
| Dense $h$; dense $\mathcal V$ | 0.26; 0.30 | 0.26; 0.33 | 0.25; 0.31 | 0.26; 0.32 |

  The energy limits are cautious sums without cancellation. The actions, whose limits are sharper, and the bits carry the test.
- *Exact energies* of the exported S1: −2.856325523771209 hartree in binary64 and −2.856325523771191 in binary128 and MPFR, those of the [pilot](../notes/gausslet/g4-executable-notes.md#pilot).
- *Faults.* 29 damaged exports are refused in each type with kind, place and reason, three undamaged ones are accepted: format, types, members, shape, unit, stated order, order of the matrices in a file, sign, one bit, short and missing file, exchanged names and contents of two sets, exchanged axes, fields and counts of records, missing interaction, last bit of an error field, bank, budget of the line, amplitudes made for another precision, a site moved by ten radii near the origin and at $2^{21}$ bohr (in binary32 the second site, because ten radii of the first are no change there), unit of a number in the record of the weights, weights of a quarter.
- *Line data.* Two preparations gave equal files; the test makes them again and compares every number (3 s for 256 bits, so it is a default test in builds with MPFR). The line from the data is that of the reader of the older tests in every bit. An unknown name and 300 bits are refused at their keys.
- *Stored export.* S3 in binary64, 53 kB, accepted on the host that wrote it. Another processor sees it first in the CI.

**Mutations**, each in a private copy: 13 of 13 found.

| Change | Found by |
| --- | --- |
| Two names of a record exchanged in writer and reader; positions and radii exchanged in both | list of names |
| Exponent and projection exchanged in the shape, in both; orbitals transposed; other unit of $P$ in both | independent reader, probe |
| Records rounded to binary32 | names, bits |
| No comparison of the line; radius of a site twenty times; no condition on the weights; no relations of G2; names of files not tested; version not tested | the fault that belongs to it |
| Bound of the preparation not rounded outward | comparison of the lines |

A changed digit of an amplitude in a data file is refused by the check and by the comparison.

<a id="part-a-correction"></a>
**Review and correction**, 2026-12-30; the reviewer looked at the corrected test of the sites again and accepted it with one change of the text on large coordinates. The review found one major and two minor points; numbers, orders, weights and line data were confirmed by a reader of its own. All three were applied:

- *Test (b)* accepted a site moved by 13 radii at $2^{21}$ bohr in binary64. Repeated with the existing far case: a move by 6.9 radii passed in binary64, binary128 and MPFR. The test has [two conditions](../design/gausslet-executable.md#implementation-a) now. The form of the plan, the density at $x$ times the radius, had refused correct data in binary32.
- *New test `moves`*, on maps alone: three strengths, two core sizes, one or two centers, a first center at 0 and at $2^0$ to $2^{30}$ bohr, 31 sites each. In every type each site is accepted (2046 in binary32, 2232 in the others) and refused after a move by ten radii both ways, or to the next number where ten radii are none (681 of 4092 moves in binary32, 82 to 102 of 4464 in the others).
- *Independent reader:* it uses the numbers of electrons and no longer assumes a neutral system; S7 tests this.
- *Units:* `largest` and `scale` in the record of the weights are quantities. The stored export was made again; its files are the same, and the document differs in these two members only.

| Mutation of the corrected test | Found by |
| --- | --- |
| No slope condition | `moves` in 53 and 113 bits, far fault |
| No interval condition | `moves` in binary32, one site at $2^{30}$ bohr |
| Density at the site only | correct data refused: `moves`, far case and faults in binary32 |
| Radius ten times | `moves`, both moved sites |
| Strength ignored in the density | `moves`, far case |
| Other unit of the two numbers in writer and reader | stored export, fault of the unit |


**Tests** on the corrected text, label `G4`: all 43 passed in Release, the `long` ones included, with 8 processes in 9.5 minutes. Default ones take at most 13 s (S3 in binary128 and the one-body data in MPFR; all others at most 7 s); `long` are the wide types on S1, S2, S4 to S6, the far nucleus and the faults, and S3 in MPFR: at most 89 s with 113 bits, 169 to 502 s with 256 bits (S4 is the longest). With sanitizers the 18 default ones passed without a report, at most 11 s; faults and few sites of binary32 and 64 need 16 to 40 s there, are `long` in such a build and passed too. S1, S2, S4 and the wide types did not run there, except the comparison of the line and `moves`. The default tests of `gausslet-product-*` passed before the correction, which changed nothing that they use.

**Not covered.** A big-endian machine; an export written by another compiler; the program, its keys and the publication of the files (part B); the reading of full systems ([part C](#part-c-record)); a changed element whose checksum was adapted, if it is not the largest and no dense matrix is there.

<a id="part-b-record"></a>
## Part B: record

2026-12-30, implementation by Pi, Claude Opus 5.6; review by Pi, GPT 6.3 Astra; judgement and [correction](#part-b-correction) by Pi, Claude Opus 5.6. Base `304684f` with part A, GCC 15.2, one thread for each test, shared host with a load near 20. No module of G0 to G3 changed.

| File | Content |
| --- | --- |
| [`main.cpp`](../../apps/gausslet_scf/main.cpp), [`input.hpp`](../../apps/gausslet_scf/input.hpp), [`report.hpp`](../../apps/gausslet_scf/report.hpp) | program: order of a run, keys, results and texts |
| [`test_output.cpp`](../../apps/gausslet_scf/tests/test_output.cpp) | direct calls of the modules with requests of its own, compared with an output document |
| [`test_gausslet_scf.py`](../../apps/gausslet_scf/tests/test_gausslet_scf.py) | the program as a process |
| [`gausslet_checks.py`](../../tools/mahoqc_regression/gausslet_checks.py) | checks of the harness; it, the registration of cases and samples and the check of the manual know G numbers |

Two more small sets: *S8*, LiH with two electrons too many, H off the sites and beyond the last one, axes of 3, 5 and 5 sites, every key away from its default; *S9*, He on $3^3$ sites with the goal $2^{-10}$, whose test takes 6 s in binary128. S3 and S1 are those of the plan.

**Results.**

- *Bits.* S1 to S4, S8 and S9 in all four types: every number of `results`, thresholds aside, is that of the direct calls in every bit, and all files have equal checksums. The orbital energies of two orbitals agree with the roots of the characteristic polynomial.
- *Independent reader*, S3, S8 and S9 in all types: energies, Fock matrix, residual and dense matrices of the document follow from the files alone within the counted roundings; largest share 0.04 for a part of the energy, 0.33 for a dense element.
- *Keys.* The echo of the shortest and of a complete input; every required key missing; an unknown key in every object; wrong kinds; limits from both sides, those by type in all four types: goal, tolerance of the sum, default and smallest threshold for two numbers of vectors.
- *Errors.* Each row of the [table](../design/gausslet-executable.md#messages) with kind, key and text, and no file left; of the numerical failures a missed goal only, not a refused weight or a number that is not finite. The five warnings; that on the levels and the reasons of `stalled` other than `energy_rise` with made-up results.
- *Early refusals.* Plans of 1.4 GB, 28 TB and a matrix of 9.6 TB are refused in 0.01 s with 24 MB of memory.
- *Replay.* H2 from an XYZ file in angstrom: the echo gives the same document outside `run` and 13 equal files. The lengths of `gausslet` stay in bohr.
- *Failures.* `limit_reached`, `stalled`, a directory that is not writable, a file above the limit of its size (one of the Hamiltonian, and the orbitals, which come last): status 1, no new file, every old file as before. A final name that cannot be taken: an error, no temporary file. The first example of `stalled` converged with some kernels of OpenBLAS; the one in the test stalls with all six that ran here.
- *Existing programs.* The 16 test programs of G0 to G3 and the probe of part A are the **same byte by byte** before and after the change of `io`, built with equal flags in one tree; they were compiled again, because a comment in a header changed. The 12 older programs gave equal documents (outside `run` and the version) and equal files for all 205 inputs of regressions and samples that name one of them, as they stand, in binary64 but for the samples in other types.
- *Samples*, each once: small He 1.3 s, He 24 s and 47 MiB, LiH 99 s and 118 MiB. Their energies, −2.861637429896 and −7.987243460600 hartree, are those of the [record of G3](gausslet-rhf.md#b-energies).

**Regression cases.** `gausslet-h-refused` is in the tree. The four with numbers are ready but not there: their references must [name a commit](../design/regression-harness.md#updating-references) that has the program. Rehearsed in a private copy with references of this state: all eight runs pass, those in binary32 and binary64 also with four other kernels of OpenBLAS. There the total energies change by at most $5\times10^{-14}$ hartree in binary64 (Be; tolerance $1.6\times10^{-12}$) and $2\times10^{-6}$ in binary32 ($1.3\times10^{-4}$).

**Mutations**, each in a private copy of the program: 14 of 14 found.

| Change | Found by |
| --- | --- |
| Lengths of `gausslet` in the unit of the geometry | replay with an XYZ file |
| $f_{\rm c}$ ignored; `more_sites` lost; `both` and `first` exchanged; limit of dense matrices not passed on | direct calls |
| $E_{\rm nuc}$ in `one_electron`; $\epsilon_{ba}$ for $\epsilon_{ab}$; $u_E$ without the metric; rounding of the first update; distances of another axis | direct calls |
| Planned bytes without the solver | direct calls, early refusals |
| Files of the Hamiltonian published before the orbitals are written; the limit of the updates taken for converged | failures |
| Threshold rounded through binary64 | ranges in binary128; *survived first*, because the default is a power of two there, so a given threshold is tested as well |

<a id="part-b-correction"></a>
**Review and correction**, 2026-12-30. The review found no wrong energy; a reader of its own confirmed the numbers of HeH$^+$ in binary32 and 64 from the files. Its six major points concern the reported distance of a nucleus and texts of the manual:

- *Nearest site.* He on site 0 with the given sites 1 to 3 was reported at the distance 0 without a warning, because the plan measures to the nearest integer. The program now takes the [nearest kept site](../design/gausslet-executable.md#implementation-b), for output and warning alike. S8 has such a nucleus too, H beyond the last site of $z$; the comparison with direct calls had the same mistake and now forms the least distance over all sites. The new test `distances` has He one and two sites beyond the box in all four types and, in binary64, H beyond the last site between two integers, compared with [`GCM-EQ-001`](../formulation/gausslet/mapped-integrals.md#gcm-eq-001) formed in Python, and a nucleus that shares a center with another one under `both`.
- *Keys.* A sum without two regular nodes has its key; given sites beyond the line are refused before the plan, which had named the range of the sum or no key. Tested with sites of a molecule that is too long and with two margins too.
- *Manual and design:* `on_sites` concerns centers of the map; the three parts of the error of the Gaussian sum; what the shares of G3 are and that they contain nothing on other solutions; the cautious rounding of binary32 belongs to the full basis; dependent starting functions are dropped; `least_shift` can change the state that is reached; an error during the renaming can leave files; bits of MPFR that are `unsupported`.

Mutations of the correction: 5 of 5 found (distance of the plan in both places or in the warning only, last site ignored, by `distances`; either test of the sites left out, by `errors`).

**Tests** before the review, 8 processes, load near 20. *Release:* the 24 default tests of the program (at most 7 s) with those of the export, `io`, samples, harness, manual check, version and repository rules, 126 in all, passed; the 10 `long` ones too: at most 165 s with 113 bits, 16 to 921 s with 256 bits (S4 is the longest).
*Sanitizers:* no report. Default there are keys, early refusals, texts, ranges, harness and S9 of the narrow types, at most 8 s; the other tests of binary32 and 64 and the ranges with 256 bits take 18 to 112 s, are `long` in such a build and passed too. S1 to S4, S8 and S9 in the wide types did not run there.
*After the correction*, Release, 8 processes: all default tests of the label `G4` (64), those of `io`, samples, harness, manual check, version and repository rules passed, those of the program in at most 10 s; of the `long` ones S3 and S8 and `distances` in the wide types passed too, at most 386 s. The other `long` tests did not run again: in S1 to S4 and S9 every nucleus lies inside the box, where the distance is the same number, and nothing else that they use changed.

*Corrected after the first CI run*, 2026-12-30: S8 in binary32 did not converge there. Its energy is 342 hartree, and the default threshold of $2.5\cdot10^{-3}$ is about 80 spacings of the type at this value: three of five OpenBLAS kernels stop with `not_converged`, as they should, two reach $7\cdot10^{-4}$. The test now asks for 0.1 hartree in binary32; every kernel has 0.013 after the sixth update. The program is unchanged.

*Corrected during G5*, 2026-12-30: the direct calls of [`test_output.cpp`](../../apps/gausslet_scf/tests/test_output.cpp) took the number of BLAS threads from the environment, the program takes one. With more threads the bits differ, and S2 and S4 in binary32 and binary64 failed in a CI run of G5. The test program sets one thread now ([record](gausslet-mp2.md#thread-correction)). A fault of the test since this part; no computed number was wrong, and the program is unchanged.

**Not covered.** Full systems beyond the samples, and their exports ([part C](#part-c-record)); a warning on the levels from a real run; a hostile environment for this program, whose reading of numbers and context is that of the others; other processors.

<a id="part-c-method"></a>
## Part C: how it is measured

2026-12-30, implementation, judgement and correction by Pi, Claude Opus 5.6; review by Pi, GPT 6.3 Astra. [Results](#part-c-record) are below. One script, [`measure-gausslet-scf.py`](../../tools/reference/measure-gausslet-scf.py), has the inputs (the [helium sample](../../samples/G000004/gausslet-he/README.md) with stated changes), starts the program and judges its output by the limits [below](#precision-chain). It is run by hand and is no CTest, because two of its runs take 22 and 44 minutes:

```bash
python3 tools/reference/measure-gausslet-scf.py list
python3 tools/reference/measure-gausslet-scf.py run --jobs 8 --results <folder> \
    --program <build>/bin/mahoqc-gausslet-scf --probe <build>/apps/test_gausslet_data
python3 tools/reference/measure-gausslet-scf.py judge --results <folder>
```

- *Computation and judgement are separate.* A result is bound to the SHA-256 of program and input and is reused while these stay. `judge` needs NumPy, `run` does not. `--small` takes small sets in place of the full systems, `rules` judges made-up numbers just inside and just outside each limit.
- *Taken from outside the output:* $\lambda_1$ and the energies, residuals and $s$ of [G3](gausslet-rhf.md#b-energies), the last three with all bits from the stored results of its tests, and $E_{\rm ref}$.
- *Readings where the plan is silent, fixed before the full runs.* Limit 5: the unit is the largest element of the same matrix, for each exponent and projection; a pair factor counts as rule U if neither run has a node by rule V; both goals are judged. Limits 1 and 2: sites, terms and line must be equal.
- *Sizes.* The full helium runs must have 50653 functions and 54 terms, 95 with the production settings, since the types are otherwise compared with each other only.
- *Energy from the rebuilt factors.* The probe of part A has a mode for a given file. Its answer is bound to its digest, its exit status and the output it belongs to.
- *Limit 4 for the full systems* was [added to the plan](#other-measurements) before the full runs.

<a id="part-c-record"></a>
## Part C: record

2026-12-30. The review before the full runs found no major point. Its corrections concern the script (answers of the probe bound to their run, sizes of the plan tested, type of a shown estimate) and the mode of the probe that forms the energy again. Then all 20 runs were made **once**, with 8 processes in 44 minutes, and judged once; no limit was changed. GCC 15.2, Release, one thread each, AMD Ryzen Threadripper 3970X, load near 7.
Program `mahoqc-gausslet-scf`, SHA-256 `ad65650368ee904d6d2bdcfaa0de21313b5057673b88263ac45c5f213d69aadd`, that of the end of part B; probe `6ec4e4161e721f3a08c47981fd077a6c599d4ff46cff21c18aab266a53918b86`.

**Limits**, energies in hartree. All are met.

| Limit | Value | Limit |
| --- | --- | --- |
| 1: He, binary32 against binary64 | $6.1\times10^{-5}$ | $1.7\times10^{-4}$ |
| 2: He, binary64 against binary128 | $1.7\times10^{-13}$ | $3.2\times10^{-13}$ |
| 2 for the production settings | $2.3\times10^{-13}$ | $3.3\times10^{-13}$ |
| 4: S3 in binary32; binary64 | $6.1\times10^{-7}$; $2.0\times10^{-15}$ | $2.7\times10^{-5}$; $5.0\times10^{-14}$ |
| 4: S3 in binary128; MPFR | $1.9\times10^{-33}$; $2.0\times10^{-76}$ | $4.3\times10^{-32}$; $3.9\times10^{-75}$ |
| 5: binary128 against MPFR, goal $2^{-44}$; it was $4.8\times10^{-17}$ at $2^{-20}$ | $1.7\times10^{-24}$ | $7.3\times10^{-22}$ |
| 5: sites, weights, $T$, $I$, $P$ by rule U, both goals; largest difference, of $I$ | $3.5\times10^{-32}$ | $7.9\times10^{-31}$ |
| He, H2, Be, LiH against G3 | 0, **equal in every bit** | $4.7\times10^{-13}$ (H2) to $3.8\times10^{-12}$ (Be) |
| Energy from the rebuilt factors, the same four | equal in every bit | equal |
| Limit 4 for full systems, He: three runs in binary64; binary32 | at most $0.17\,s$; $0.13\,s$ | $s$ |
| The same, H2; Be; LiH | $0.37\,s$; $0.42\,s$; $0.79\,s$ | $s$ |
| The same, H2 at 45°, `both`; `first` | $0.26\,s$; $0.15\,s$ | $s$ |
| The same, LiH with `first` | $1.44\times10^{-12}=\mathbf{0.97}\,s$ | $1.49\times10^{-12}$ |

The last row passes by 3 % only. The rounding of the Python energy does not decide it: with sites, terms and orbitals in reverse order it changes by $10^{-18}$ hartree. So $s$ is the size of the rounding and **no cautious bound**; for LiH the rounding nearly reaches it.

| Energies of He | common request, 54 terms | production, 95 terms |
| --- | --- | --- |
| binary32 | −2.8615763 | – |
| binary64 | −2.861637430600112 | −2.861637429895908 |
| binary128 | −2.861637430600277948 | −2.861637429896137186 |

**Reported, without a limit.**

- *Quotients* $|E_p-E_{p'}|/(2^{-p}|E|)$: 358 for binary32, 522 for binary64, 721 with the production settings. The energy loses 8 to 10 bits in both types, so the difference follows the precision.
- *Integers of the records* (nodes, halos, windows, rules): no difference between the types in any of the three pairs.
- *Parts of the energy*, largest differences: $1.1\times10^{-4}$ (one-electron) in binary32, $5.8\times10^{-12}$ and $5.9\times10^{-12}$ (kinetic) in binary64. Orbital energy: $3.0\times10^{-5}$, $1.3\times10^{-12}$, $1.3\times10^{-12}$.
- *Pair factors with rule V*, binary128 against MPFR: $4.2\times10^{-15}$ at the goal $2^{-20}$, $1.9\times10^{-22}$ at $2^{-44}$, the expected effect of its cuts.

*Nuclei off the sites, molecules off the axes*, binary64; the last column is $E_{\rm d}-E_{\rm ref}$. The rows at the point stand beside them for comparison:

| Calculation | Functions | Distance of the second nucleus, sites | Energy, hartree | Above the reference, mEh |
| --- | --- | --- | --- | --- |
| H2 along $z$, `both` | 71874 | 0 | −1.133612253947 | 0.0173 |
| H2 at 45°, `both` | 152592 | 0 | −1.133617226471 | 0.0123 |
| H2 at 45°, `first` | 130977 | 0.21 on $x$ and $z$ | −1.133609801078 | 0.0198 |
| LiH along $z$, `both` | 127756 | 0 | −7.987243460600 | 0.1088 |
| LiH along $z$, `first` | 122713 | 0.16 on $z$ | −7.987237038004 | 0.1152 |

The strength differs too: `both` lowers it from 0.28 to 0.265 (H2 at 45°), 0.274 and 0.271 (H2 and LiH along $z$). So the rows do not separate the effect of the distance from that of the finer grid.

*Times and memory:* He 7, 9 and 1318 s for the common request in the three types, 25 s and 44 minutes with the production settings; 23 to 97 s for the other full systems, at most 118 MiB. S1 with the goal $2^{-44}$ in MPFR 6 minutes, 464 MiB. No run came near three times its estimate.

**Judgement on made-up numbers:** 45, just inside and just outside each limit and for damaged answers of the probe, as expected. **Mutations:** 8 of 8 found: factor of $c$; $2^{-15}$; unit of the arrays; interaction without the weights; exchange of two orbitals once; status of the probe ignored; answer for another output accepted; number of terms not compared. The whole way was rehearsed on small sets before. The 26 default tests of the export passed with the changed probe.

**Not shown.**

- *Limit 2 tests the agreement at the lower precision.* A result in binary128 that had only the bits of binary64 would pass it. binary128 and MPFR themselves are tested by limits 4 and 5, on small sets only; a fault of binary128 that needs the full size is not excluded.
- A common fault of all types, and the error of basis, diagonal rule and sum, which are the same on purpose.
- Equal bits with G3 hold for one build and one kernel of OpenBLAS on one host.
- The two orientations of H2 and the nuclei off the sites are single calculations from one start each. They are no share of the error and support no default. MPFR at full size, and binary32 for the other systems, did not run.

<a id="precision-chain"></a>
## Precision of a whole calculation

*Owner item of 2026-12-29.* He with the candidate basis ($\gamma_0=0.28$, $f_{\rm c}=1$, $\ell=B=10$, 50653 functions) through the program, from the integrals to the energy. **All types have the same request**, so that basis, nodes and sum are the same and only the arithmetic differs: `integral_bits` 20, sum ($10^{-6}$, 75, $4\times10^4$) with 54 terms, both within what binary32 [admits](../design/gausslet-integrals.md#accuracy-goals), a tolerance of four roundoffs and less than 24 bits. $E_p$ is the energy with $p$ bits.

| Run | $\tau_{\mathcal R}$, hartree | Reason |
| --- | --- | --- |
| binary32 | $e^{3/8}=2.5\times10^{-3}$ | the [default](../design/gausslet-executable.md#threshold) |
| binary64 | $10^{-9}$ | with $\lambda_1=0.789$ the convergence leaves $3\times10^{-18}$ hartree, below the rounding; the default would leave $5\times10^{-12}$, above it |
| binary128 | $10^{-10}$ | leaves $3\times10^{-20}$, far below the rounding of binary64 |

**Limits, fixed before the measurement.** With the *typical* rounding $s_p$ that the program returns ([estimate](../design/gausslet-rhf.md#allowance)) and $c_p=2\|\mathcal R\|^2/\lambda_1$ from [`GRH-EQ-009`](../formulation/gausslet/gausslet-rhf.md#grh-eq-009):

1. $|E_{24}-E_{53}|\le s_{24}+s_{53}+c_{24}+c_{53}$, near $1.8\times10^{-4}$ hartree.
2. $|E_{53}-E_{113}|\le s_{53}+s_{113}+c_{53}+c_{113}$, near $3.3\times10^{-13}$ hartree.
3. Differences of the parts of the energy and of the orbital energy: *reported*, without a limit. The parts have errors of first order in the residual, so in binary32 the threshold decides them.
4. *Arithmetic on given arrays*, in every type: the energy of the exported orbitals from the exported arrays, formed by the oracle with exact fractions on S3, differs from the returned one by at most $s_p$. This tests binary128 and MPFR themselves; the full system uses binary128 only as a reference.
5. *Binary128 against MPFR* on S1: the difference is $4.8\times10^{-17}$ hartree at the goal $2^{-20}$, far above $s_{113}$, because a [cut of rule V](../notes/gausslet/g4-executable-notes.md#ties) depends on a rounding. It must fall by at least $2^{-16}$ with the goal $2^{-44}$ (`more_sites` 12, because these few sites are refused otherwise), and sites, weights, $T$, $I$ and the pair factors without rule V must agree within $2^{-100}$ of the largest element.

$s_p$ is proportional to $2^{-p}$ and otherwise the same in all types, so limits 1 and 2 say that the difference follows the precision. The quotients $|E_p-E_{p'}|/(2^{-p}|E|)$ are reported. *If 2 fails* but the difference is below $u_E$, the arrays differ, not the arithmetic: then sites, halos and steps of the records are compared, and the result is *unresolved* until the cause is known. No limit is changed.

*Not blind:* the [pilot](../notes/gausslet/g4-executable-notes.md#pilot) made these runs with a private program.

*What it does not show.* A common fault of all types; the error of the basis or of the steps, which are the same on purpose. For the production settings (goal $2^{-40}$, 95 terms) binary64 against binary128 is reported with the same limit 2; the finer preparation was a [row of G3](gausslet-rhf.md#steps).

**MPFR at full size is not planned.** One process would need about two hours ([pilot](../notes/gausslet/g4-executable-notes.md#pilot)), and what it would add, a reference for binary128, limits 4 and 5 give on small sets.

<a id="other-measurements"></a>
## Other measurements

| Calculation, binary64 | Compared with | Limit |
| --- | --- | --- |
| He, H2, Be, LiH at the candidate point with the starts S1 of G3 | energies $E_{\rm d}$ of the [record of G3](gausslet-rhf.md#e-shares) | $s+s'+c+c'$; equal bits are expected with the same kernel and reported |
| Their exports | read, rebuilt, energy of the exported orbitals by `closed_shell_fock` on the rebuilt factors | equal in every bit |
| Every full run in binary32 and binary64. *Added 2026-12-30, before the full runs* | energy of the exported orbitals from the exported arrays, formed in Python with 64 bits, limit 4 for full systems. Its own rounding is not bounded, but has 11 bits more than binary64 | $s$ |
| H2 at 45° between $x$ and $z$, `both` and `first`; LiH along $z$ with `first` | $E_{\rm ref}$ of [part C of G3](gausslet-rhf.md#c-reference) | none, *reported*: first energies for nuclei off the sites and molecules off the axes, for the manual. They are no share and support no default |

<a id="regressions-samples"></a>
## Regressions, samples, manual

G4 has an executable, so [criteria 6 and 8](../../ROADMAP.md#exit-criteria) apply, for the first time in this line.

| Case, `regressions/G000004/` | Types | Content |
| --- | --- | --- |
| `gausslet-he-small` | binary32, binary64 | S1 with the goal $2^{-12}$, for both types |
| `gausslet-h2-small` | binary64 | S2, two centers |
| `gausslet-be-small` | binary64 | S4, two orbitals |
| `gausslet-he-sites` | binary128, MPFR, binary64 | He on $3^3$ sites, $\gamma_0=1$, sum of S3, goal $2^{-16}$, dense matrices. *Changed in part B:* S3 takes 42 s in MPFR, this one 20 s |
| `gausslet-h-refused` | binary64 | expected error: one electron |

Compared are the energy and its parts, the orbital energies and the integers of basis and export; tolerances $4(s+c)$ by type for the total energy, with the typical rounding $s$ and the estimate of the convergence $c$ (`error_estimates.convergence`) of the case. *Changed in part B:* the parts and the orbital energies are of first order in the residual, so they have $4(s+\|\mathcal R\|)$; H2, Be and He on few sites have $\tau_{\mathcal R}=10^{-9}$ hartree, so that this stays near $4\times10^{-9}$ or below. The nuclear repulsion of H2 has $4s$.
*One rule for the numbers* (exit review): $s$, $c$ and $\|\mathcal R\|$ are those that the stored reference of the same type prints; the sum times four is formed exactly and rounded **up once, to two digits**. Nothing else is rounded or chosen by hand. Checksums, orbitals, error fields and histories are not compared, because they depend on the kernel. Samples in `samples/G000004/`: `gausslet-he` (candidate settings, half a minute), `gausslet-lih` (two centers, one minute) and `gausslet-he-small`. Full systems are no default test: with sanitizers they need minutes.

The directory name needed an amendment of the rules, which allowed `M` only ([question 3](../notes/gausslet/g4-executable-notes.md#owner-questions)); it is made in part B, in the [ROADMAP](../../ROADMAP.md#exit-criteria), the [rules of the regressions](../../regressions/README.md) and the [harness](../design/regression-harness.md#milestone-directories).

<a id="parts"></a>
## Parts, order and time

By the [rules from G4 on](../notes/gausslet/g3-gausslet-rhf-notes.md#decisions-qa): small cases, the one review with the one correction, long runs once, judgement. During a part tests run in GCC Release; the final code is tested once there and with sanitizers.

| | A: line data and format | B: executable | C: measurements and closure |
| --- | --- | --- | --- |
| Kind | library and program code, full QA | program, full QA | measurement and documents |
| Content | Data files with record, tool and check; line from the data; writer and reader; Python oracle | `mahoqc-gausslet-scf`, section in `io`, manual, regression cases and harness, samples, schema and architecture documents | He in three types, four systems, nuclei off the sites; closure |
| Small cases before the review | S1 to S4 in all types: bits, oracle, faults | all tests of the table for the program, regressions | one run of S1 through each script, with the limits on made-up numbers |
| Long runs after it | line data made again with 256 bits; MPFR tests | none | the [chain](#precision-chain) and the [other measurements](#other-measurements), up to 8 processes |
| Accepted if | every value returns in every bit in four types; oracle within its limits; every fault refused; numbers of G2 unchanged | every key and error tested; replay; equal bits to the modules; manual check passes; outputs of the existing programs and the probes of G1 to G3 unchanged | limits 1, 2, 4 and 5 met; energies of G3 found again; reported rows entered |
| Mutations | about 10 | about 10 | 3 or 4 |
| **Estimated time** | **about 2 h** | **about 3 h 30 min** | **about 2 h, then the closure 1 to 3 h** |
| of which: writing | 15 min | 25 min | 10 min |
| builds, small tests, mutations | 45 min | 1 h 45 min | 20 min |
| review; correction | 10; 25 min | 15; 40 min | 10; 15 min |
| long runs | 10 min, beside the rest | – | 45 min |
| final tests in two builds | 25 min | 25 min | 20 min |

*Basis of the estimate.* The parts are done by AI agents, so the times are theirs and not those of people. *Writing:* an agent of this kind writes 1000 tokens in about 7 s; the implementations of G3 needed 80 000 to 230 000 tokens, that is 10 to 30 minutes. The rest is computing. *Whole parts* of G3, sums of the sessions from their logs: A 2.9 h, B 6.9 h, C 4.2 h, D 8.2 h, E 2.8 h; reviews took 5 to 10 minutes, corrections 0.5 to 1.6 h.
B, C and D had two to four rounds of review and D and E up to three complete long runs; both are excluded now. *Long runs* from the [pilot](../notes/gausslet/g4-executable-notes.md#pilot). *Closure:* its time depends on the long tests that the CI cannot run. That of G3 had done 236 of 1004 after 33 minutes, beside other work, which by the count alone means 2 to 3 h. G4 changes no module of the line, and the records of G2 and G3 are bound to their programs. If these are the same byte by byte after part B, the records are read again and not computed, and the closure takes about an hour; part B checks this. Today none of their test programs contains the reader of input documents, the only code of `io` that changes.
Not contained: waiting for the owner, and the CI, about 2.5 h for each part beside the work. A second finding on a computed result adds about an hour.

*Stop rule.* If a part takes twice its estimate, or a long run three times its pilot, work stops and the owner is asked.

<a id="exit-review"></a>
## Exit review

2026-12-30, by Pi, GPT 6.3 Astra, on `304684f` with the uncommitted parts A to C; judgement and correction by Pi, Claude Opus 5.6. No new difference of an energy was found. Library and program are unchanged, SHA-256 `ad656503...` as in part C.

| Finding | What became of it |
| --- | --- |
| 1 major: the manual gave numbers of binary32 for settings that this type refuses | Applied: the [settings](../manual/mahoqc-gausslet-scf.md#precision-of-helium) with 54 terms, run again: −2.8615763 hartree, typical rounding $1.7\times10^{-4}$, cautious 18 hartree; the refusals confirmed |
| 2 major: manual silent on names of the dense files, null members, counts, terms, units of the export | Applied: names, members and an index with units and links to the format |
| 3 major: two common rules of the manual do not hold for this program | Applied in the pages on input and output |
| 4 major: no record of the whole manual against the programs | Applied, [below](#manual-run) |
| 5 minor: dense matrices for few functions only; an obsolete sentence on directories | Applied: [departure](#dense-departure), accepted by the owner on 2026-12-30 |
| 6 minor: the harness accepted a missing dense matrix or pair file | Applied: it requires a file for every requested array and reads all files of a run. Test in all types; 4 of 4 mutations found (dense null accepted, problems of files ignored, files of a run not read, pair file not required) |
| 7 minor: tolerances of the cases not exactly those of the rule | Applied: one [rule](#regressions-samples) with one rounding, formed by a script from the reference. The factor is unchanged. All eight runs rehearsed with it pass |

<a id="manual-run"></a>
**The manual against the programs.** All 20 pages were read, and their commands and examples run with the 13 programs of this state (Release, GCC 15.2, all four types), each in its own copy, in a few minutes:

- every step of *Getting started* after the build; the command blocks of the pages of `mahoqc-cc`, `mahoqc-mp2`, `mahoqc-mp2-gradient` and this program with their Python programs; the commands of all 43 samples;
- about 70 further calculations for the numbers that the pages print, in the types that they name: energies, gradients, optimizations, frequencies, density matrices, thresholds, the iterations and energies of the table of costs, the states of OH. All agree in the printed digits;
- 185 wrong or extreme inputs for the tables of errors, with kind, location and text. The programs behave as the pages say;
- installation into a new directory and a run from there; the three configurations of the page on installation; the regression cases of M0 to M9 in binary64, the single case, and the tests with the labels `M3` (without `long`) and `regression` (323, all types of the build): all passed.

*Found:* the texts of findings 1 to 3; the limit of 58 atoms in binary32, which holds for this program too and is found after the integrals only (now in the manual); and that the page on installation did not name the labels of this line.
*Not run:* the builds of the page on installation and the complete and the `long` test suites (part of the CI and of the closure); helium in binary128 with the measured settings (44 minutes, part C); times and memory of the older pages, which belong to other hosts and days; examples without a complete input (nearly dependent chains of hydrogen, NO2, the timing of CASCI in 6-31G, the triangle with a soft spring). Rows of the tables of errors that need a damaged file, a full disk or an internal failure were read and not run.

<a id="exit-criteria"></a>
## Exit criteria

State of 2026-12-30. G4 is **closed**; the owner accepted it on 2026-12-30.

| Criterion | For G4 | State |
| --- | --- | --- |
| 1, 2 | nothing new: the sources, derivations and formulations of G1 to G3; checked that this stayed so | met |
| 3 | [design](../design/gausslet-executable.md) | met |
| 4 | every type through the program | met |
| 5 | records of A to C here | met; the [departure](#dense-departure) accepted by the owner on 2026-12-30 |
| 6 | the cases above and those of every earlier milestone | five cases, with references of a clean build of `217e26a`; all cases passed in the CI |
| 7 | [derivation map](../provenance/derivation-map.md) | met |
| 8 | page of the program, the lines in the common pages, and the whole manual read against the code | met with the [limits above](#manual-run) |
| *Also* | CI, one run for the three parts | met: commit `4b9153f`, `checks`, `full-release` and `full` (1494 of 1494) |
| | long checks at the closure | met: same commit, `long` 185 of 185 and `long-mpfr` 51 of 51, started by hand |
| | exit review | done, corrections applied |
| | acceptance by the owner, of G3 before it | G3, parts A to C of G4 and G4 as a whole on 2026-12-30 |

*Not covered by G4:* open shells, correlation, gradients; charges above 4; more than two nuclei in an energy; big-endian machines; an export in another program than Python.
