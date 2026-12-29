# Verification plan of G4: executable and export

2026-12-29, accepted by the owner the same day with the [nine recommendations](../notes/gausslet/g4-executable-notes.md#owner-questions); no review by a second agent, since it changes documents only. AI assistance: Pi, Claude Opus 5.6. No test of it exists. [Design](../design/gausslet-executable.md), [notes with the pilot](../notes/gausslet/g4-executable-notes.md).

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

Small sets, one thread. *S1*: He, $\gamma_0=0.6$, $B=4$, sum ($10^{-3}$, 40, 200) with 18 terms, 1331 functions. *S2*: H2 at 1.4 bohr with the same settings, `both`, 1701 functions. *S3*: He on $5^3$ sites, so that a dense matrix has 125 rows. *S4*: Be as S1, two orbitals. Their energies have no physical meaning.

| Test | Limit | Types |
| --- | --- | --- |
| Write, read, rebuild: every number of `HamiltonianData`, S1 to S4 with and without dense matrices | equal in every bit | all |
| Python oracle on S3, for S1 one action each of $h$ and $\mathcal V$ on the orbitals | the [counts](../design/gausslet-rhf.md#rounding) of the roundings times the positive sums, formed by the oracle | all; MPFR `long` |
| Reader against faults: other version, name, type, shape, order of a matrix, sign, one bit in a file, missing file, exchanged files of two sets, line of another precision, a site moved by ten radii, weight ratio | refused, with the reason that belongs to it | all, one fault each |
| Export made on the development host and stored (S3, binary64) read on another processor | accepted | binary64 |
| Line data: digests; made again | equal numbers | 53, 113, 256 bits |
| Every key: default in the echo, limits from both sides, unknown and missing keys, every row of the [table of errors](../design/gausslet-executable.md#messages) with kind and location | exact | binary64; ranges by type in all |
| Refusals by size and memory come before any integral | time and largest allocation | binary64 |
| Program against direct calls of the modules with the same request, S1, S2, S4 | equal in every bit | all |
| Replay from the echoed input | equal document outside `run`, equal files | binary64 |
| Failures: `stalled`, `limit_reached`, directory not writable | status 1, no new file, old files unchanged | binary64 |
| Precision on S1 and S3: threshold $e^{3/8}$, for limit 5 $2\times10^{-17}$ | [below](#precision-chain) | all; MPFR `long` |

Default tests at most 15 s in every build in which they are default, `long` ones as in [G3](gausslet-rhf.md#parts). S1 takes 2 s and S2 4 s in binary64, S1 30 s in binary128 (*pilot*, Release, loaded host).

**Mutations**, about 20 in all, among them: weights divided in the exported $P$; axes of different sets exchanged; $n_x$ and $n_z$ exchanged in the order; $E_{\rm nuc}$ added to `one_electron`; exponent and projection exchanged in the shape; record type written as array type in binary32; orbitals transposed; $\epsilon_{ab}$ for $\epsilon_{ba}$; geometry in angstrom used for lengths of `gausslet`; $f_{\rm c}$ ignored; `more_sites` lost; threshold in another type rounded through binary64; line data of 53 bits for binary128; $u_E$ without one field; file published before a failed check.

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
| H2 at 45° between $x$ and $z$, `both` and `first`; LiH along $z$ with `first` | $E_{\rm ref}$ of [part C of G3](gausslet-rhf.md#c-reference) | none, *reported*: first energies for nuclei off the sites and molecules off the axes, for the manual. They are no share and support no default |

<a id="regressions-samples"></a>
## Regressions, samples, manual

G4 has an executable, so [criteria 6 and 8](../../ROADMAP.md#exit-criteria) apply, for the first time in this line.

| Case, `regressions/G000004/` | Types | Content |
| --- | --- | --- |
| `gausslet-he-small` | binary32, binary64 | S1 |
| `gausslet-h2-small` | binary64 | S2, two centers |
| `gausslet-be-small` | binary64 | S4, two orbitals |
| `gausslet-he-sites` | binary128, MPFR, binary64 | S3 with few terms, so that it stays below 30 s |
| `gausslet-h-refused` | binary64 | expected error: one electron |

Compared are the energy and its parts, the orbital energies and the integers of basis and export; tolerances $4(s+c)$ by type. Checksums, orbitals, error fields and histories are not compared, because they depend on the kernel. Samples in `samples/G000004/`: `gausslet-he` (candidate settings, half a minute), `gausslet-lih` (two centers, one minute) and `gausslet-he-small`. Full systems are no default test: with sanitizers they need minutes.

The directory name needs an amendment of the rules, because these allow `M` only: [question 3](../notes/gausslet/g4-executable-notes.md#owner-questions).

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

<a id="exit-criteria"></a>
## Exit criteria

| Criterion | For G4 |
| --- | --- |
| 1, 2 | nothing new: the sources, derivations and formulations of G1 to G3; checked at the closure that this stayed so |
| 3 | [design](../design/gausslet-executable.md) |
| 4 | every type through the program |
| 5 | records of A to C here |
| 6 | the cases above and those of every earlier milestone |
| 7 | [derivation map](../provenance/derivation-map.md) |
| 8 | page of the program, the lines in the common pages, and the whole manual read against the code |
| *Also* | CI for each part, long checks at the closure, exit review, acceptance by the owner |

*Not covered by G4:* open shells, correlation, gradients; charges above 4; more than two nuclei in an energy; big-endian machines; an export in another program than Python.
