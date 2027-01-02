# Verification of larger bases and faster Hartree–Fock (M23)

Proposed on 2027-01-02, [reviewed and judged](#review-documents) on the same day by AI agents; acceptance by the owner open. All limits below are written down **before any C++ code of M23 exists**. They cover parts 1 and 2 in detail and the exit of parts 3 and 4. Times are estimates, not results, unless a measurement is named. [Design](../design/larger-bases.md), [notes with the owner decisions](../notes/scf/m23-larger-bases-notes.md#owner-decisions-2027-01-02), [parts](../../ROADMAP.md#m23-parts).

<a id="symbolic-record"></a>
## Symbolic record

| CTest / program | What it checks | Time |
| --- | --- | ---: |
| `symbolic-averaged-atom`, [`verify_averaged_atom.py`](../../tools/symbolic/verify_averaged_atom.py) | `ATD-TR-001` to `008`: normalization, invariance, stationary point, radial form and angular factors, mean energy and terms, filling rule up to $Z=118$. The 3j formula for $\ell\le6$ only, no proof | 1 s |
| `symbolic-density-start`, [`verify_density_start.py`](../../tools/symbolic/verify_density_start.py) | `ATD-TR-009` to `011`: energy of the first determinant, symmetry for both kinds of functions, trace | 1 s |
| `symbolic-direct-fock`, [`verify_direct_fock.py`](../../tools/symbolic/verify_direct_fock.py) | `SCF-TR-007` to `010`, `ERI-TR-004`, `005`: weights, both matrices, ROHF, model of the ordered sums, range test and zero terms with and without gradual underflow | 4 s |

They run in every CI run, need the standard library of Python only and pass. They test formulas and models of the rounding, not the library.

<a id="review-documents"></a>
### Review and judgement of the documents

Reviewed on 2027-01-02 by Pi, GPT 6.3 Astra, with calculations of its own: a counterexample in MPFR, random trees of sums, all determinants of a p shell, the filling rule, and the statements of the design against headers and sources. Judged on the same day by Pi, Claude Opus 5.6, the model of the author of the mathematical documents; the first design was written by Pi, GPT 6.2 Sol. No human has reviewed them. Eleven findings, all applied, the second in another way than proposed:

| Finding | Change |
| --- | --- |
| A sum of MPFR numbers from $+0$ can become $-0$, so that leaving out zero terms could change a bit | [`ERI-EQ-110`](../derivations/integrals/electron-repulsion.md#eri-eq-110) has the condition that the other terms are admissible, with a proof and the counterexample in the exact program. The [design](../design/larger-bases.md#zero-terms) allows it in two sums, after their range test, without a loss of speed |
| "Not $N$" for an ion; an exception for molecules without electrons | "Need not be". The exception is removed instead of specified |
| Equal output was impossible, because every output contains time and duration | [What is compared](#same-output) |
| Which programs read the new keys | [Table of keys](../design/larger-bases.md#application-contract): only programs that interpret `method` refuse unknown keys in it |
| No planned test would have noticed a sum without its carried errors | `integrals-ordered-sums` and the [planted fault](#faults) |
| The model of the range test never formed a sum and rounded small products wrongly | Corrected in the exact program; the cases called exhaustive are now complete |
| The sums of the atom were not fixed, and a test could have used a limit that the tested code reports | Plain sums; the [limits](#budgets) come from the reference |
| Statements on the preliminary calculations, on Cartesian functions, on stationarity and on the size of an open atom went too far | Corrected in the [notes](../notes/scf/m23-larger-bases-notes.md) and [derivations](../derivations/scf/atomic-densities.md) |
| Long tests without number, place or total time | [Tests](#part-1) with names and times, one weekly test, a [list for the closure](#long-tests) |

*Changed by the judge beside the findings:* interfaces as code and the texts of all errors; a separate function for the start from a density, so that two starts cannot be given together; the cuts of the groups, which now give equal groups for equal costs; no members for screening before part 3. These changes have not been reviewed again.

<a id="budgets"></a>
## Limits

$e$ is the spacing at one, $\varepsilon_p=e/2$, $g_n=(1+\varepsilon_p)^n-1$. A missed limit is examined and reported. It is never widened to pass; a change is an owner decision with the numbers.

**Reference of the atoms.** `tools/reference/atomic-density-test-values.py` builds $S^\ell$, $h^\ell$ and the radial integrals $\mathsf R^k$ from [`ATD-EQ-113`](../derivations/scf/atomic-densities.md#atd-eq-113) to [`ATD-EQ-115`](../derivations/scf/atomic-densities.md#atd-eq-115) with at least $\max(256,2p)$ bits, solves the atom, and writes, with more digits than the type needs, these numbers, the solution $\varrho^\ell$ and the sensitivity $c$ below to one data file. It shares no code with the library. It checks itself: $\mathsf R^k$ against quadrature in both regions for a few powers and exponents, relative to $10^{-35}$, and everything against 64 more bits, which must agree to a tenth of the limits. The C++ test contracts the numbers of the file by [`ATD-EQ-109`](../derivations/scf/atomic-densities.md#atd-eq-109) and [`ATD-EQ-110`](../derivations/scf/atomic-densities.md#atd-eq-110), so that it has an independent $F^\ell$ **at any density**.

| Quantity | Limit and reason |
| --- | --- |
| $S^\ell$, $h^\ell$, $F^\ell$ and the value [`ATD-EQ-006`](../formulation/scf/atomic-densities.md#atd-eq-006), at the same density | $b$ = [limit of M2](integrals.md#tolerances) for each integral, carried through the sums with the magnitudes of the density, plus $g_n$ times the sum of all magnitudes, $n=K^2+2\ell+6$ for the matrices: $K^2$ for the plain sums, the rest for the mean and the few additions. The value is counted in the same way, and so is the contraction in the test. $F$ is compared, not $J$ and $K$ alone, which the library does not return |
| Criterion of the atom | The test forms $F^\ell$ from the reference at the returned density, and $\widetilde F^\ell$ and $e^\ell$ **in the returned frame $X^\ell$**, since the largest element depends on the frame. Its own two sides of [`ATD-EQ-007`](../formulation/scf/atomic-densities.md#atd-eq-007) must fulfil the criterion up to $b$. Only then the reported residual and limit are compared with them. The limit of the test is never the reported one |
| Density of the atom | Same occupations, and $\lVert\Delta\varrho\rVert_{\mathrm F}\le8(\tau+b)/c$ in an orthonormal basis of the retained space. $\tau$ is the limit of the criterion **from the reference**, as a Frobenius norm; $c$ the smallest singular value of the derivative of $e$ with respect to the density for rotations between unequal occupations. Eight allows for its variation; empirical. The bound must be below a quarter of the smallest difference of occupations, otherwise the case is not used |
| $\mathcal J[A]$, each $\mathcal K[A]$ against exact sums of the **same rounded** integrals | [`SCF-EQ-011`](../formulation/scf/hartree-fock.md#scf-eq-011) with $r=1$ and the counted $n$, for each matrix alone. No further factor |
| The same against the stored path with symmetry off | [`SCF-EQ-012`](../formulation/scf/hartree-fock.md#scf-eq-012) for these matrices. Assembled Fock matrices of ROHF are not compared in this way, because $P^\alpha$ is rounded |
| Energies of two converged runs for one state, other start or other path | $256e\max(1,\lvert E\rvert)+2\tau_E$, after rank and occupations agree; the allowance of [M3](scf.md#precision-per-type-proposed) and one threshold for each run. Empirical. Largest principal sine of the occupied spaces below $1/4$, otherwise it is another state and reported as such |
| Bits | Equal encodings, signs of zeros included |

<a id="same-output"></a>
**Same output.** Two outputs are compared byte for byte, side-car files included, error documents too, after removal of `run.started`, `run.wall_time.value` and, for two builds, `provenance.version`, `provenance.source_revision` and `provenance.compiler`. Input, name and directory of the output, directory of the basis sets and libraries are the same. For two numbers of workers `input.numerics.integral_threads` and `provenance.threads.integrals` are removed as well.

<a id="part-1"></a>
## Part 1: atomic start and first sets

`<type>`: binary32 and binary64 in every build, binary128 and mpfr-256 in builds with all types. Time of one test with sanitizers; Release is about a tenth.

| Test | What it shows | Time |
| --- | --- | ---: |
| `atomic-density-solution-<type>` | The first three rows of the limits. All types: a small open p shell and a small open d shell, both with several functions of one $\ell$. In binary64 also O in aug-cc-pVDZ (open p), Sc in 6-31G (open d), Ne in cc-pVTZ (closed) | 5–20 s |
| `atomic-density-rules-<type>` | Exact: electrons placed and not placed for a missing $\ell$, a partly dropped channel and an atom without a place; one report for equal atoms, two for other inline shells of the same element; occupied f shell; symmetric $P_0$, equal blocks for equal atoms, no scaling for an ion. Within $b$: trace, a rotation, the Cartesian form with an occupied d shell. Errors: not converged, range failure in binary32 | 1–15 s |
| `scf-density-start-<type>` | Order of calls, no call if the rank is too small, refused matrices, an accepted $P_0$ that belongs to no determinant; RHF, UHF and ROHF: first energy against [`ATD-EQ-011`](../formulation/scf/atomic-densities.md#atd-eq-011), null energy change, no pair of the start in DIIS; fixed occupations and a descent at step zero | 2–20 s |
| `atomic-start-executable` | `mahoqc-scf`, binary64: keys, errors, echo, `results.start`, warning; a replay with the same bits; restart from a run with a descent at step zero. N2 in 6-31G at 2.6 bohr reaches the state with $3\sigma_g$ occupied, whose energy is known from a run with fixed occupations | 5–25 s |
| `atomic-start-programs` | The eight other programs, one small molecule each: option accepted, `results.start` there. On both paths the start is used at the first point only | 10–30 s |
| `regression:scf-rhf-ne-ccpvtz` | Ne against the Hartree–Fock row of [Dunning (1989)](../references/bibliography.md#dunning-1989), table X, p. 1019, within $10^{-6}$ hartree, one unit of the last printed digit: half for the rounding, the rest for digits of the basis and the solution. $\tau_E,\tau_g\le10^{-10}$ hartree, spherical | 4 s; measured with model exponents for the same shells: 3.7 s, Release 0.3 s |

The existing tests of basis data cover the two new files. Their comparison with the publications is a [record](../design/larger-bases.md#basis-data-in-part-1), made once. Table X has more atoms; with [`ATD-EQ-118`](../derivations/scf/atomic-densities.md#atd-eq-118) they can test the mean energy in the reference program, but not the functional of the start. For aug-cc-pVDZ no published Hartree–Fock energy is at hand: the reference energies in the tables of [Kendall et al.](../references/bibliography.md#kendall-dunning-harrison-1992) belong to a CI. Its evidence is the printed exponents and the independent atom; this is stated in the record.

<a id="part-2-one-evaluator-workers-direct-scf"></a>
## Part 2: one evaluator, workers, direct SCF

| Test | What it shows | Time |
| --- | --- | ---: |
| `integrals-quartets-<type>` | Bits of `evaluate` and `compute_one_electron` against the reference block and the present one-electron loop: Cartesian, spherical, both; equal shells and pairs; contractions; one quartet with $\ell=6$. Same refusals, text and location for a pair that failed when it was formed, Boys function, Hermite integrals and the limit of the cofactor. Each of the three ways is taken: quick test passed, failed without need, refused. Values themselves are tested by the [tests of M2](integrals.md#implementation-correctness), which stay | 5–25 s |
| `integrals-ordered-sums` | **Exact,** every type, with the functions that the builder uses. With $H=2^p$ the group $(H,1)$ joined with $(-H)$ gives 1, in both orders; a sum without carried errors or without $c'$ gives 0. Cuts against a list of running costs in integers: all costs equal with more than 1024 quartets, and one very expensive quartet, with empty groups | 1 s |
| `integrals-coulomb-exchange-<type>` | The test writes integrals, random symmetric densities and matrices as exact numbers; a Python program forms the full sums of [`SCF-EQ-001`](../formulation/scf/hartree-fock.md#scf-eq-001) in fractions. Both kinds of functions, all numbers of images, three exchange matrices at once, one of them small and one zero. Limits [`SCF-EQ-011`](../formulation/scf/hartree-fock.md#scf-eq-011), [`SCF-EQ-012`](../formulation/scf/hartree-fock.md#scf-eq-012) | 2–20 s |
| `integrals-workers-<type>` | One and three workers: same bits of tensor and matrices, with a group that is held back so that others finish first. Two failing groups, the earlier one delayed: the error of the serial run. Bounded number of waiting groups. Refusal for an MPFR library that is not thread-safe, by a switch of the test | 2–25 s |
| `scf-direct-executable` | `mahoqc-scf`, binary64: RHF, UHF, ROHF stored against direct, symmetry on and off; `atoms` with `direct`; restart; number of builds and quartets; equal output for one and three workers; `direct` refused by another program, unread by `mahoqc-system`, screening keys unknown | 5–25 s |

Times of the evaluator, old and new, one and three workers, and of a direct build are measured once at the review on a molecule of moderate size, alone on the host. No factor is a condition; slower runs are reported to the owner.

<a id="long-tests"></a>
## Long tests and total time

| Run | What | Time |
| --- | --- | ---: |
| Every CI run | The tests above. Each part adds their names to the `--require` lists of the jobs `checks` and `full` in [`ci.yml`](../../.github/workflows/ci.yml). No test above 30 s with sanitizers; a longer one is divided | Processor time with sanitizers: part 1 about 2 min, part 2 about 3 min, twice that with all types |
| Weekly, job `long` | `integrals-quartets-range`: binary32, random shells up to $\ell=6$ with exponents from $10^{-3}$ to $10^7$, same decisions and bits. Label `long`, so that the job selects it; part 2 adds the `--require` line. The only weekly test of parts 1 and 2 | 5 min |
| Locally, once at the acceptance of part 1 | The atoms of all elements in the data of the old and new sets, in binary32 and binary64: success, unplaced electrons, refusals, convergence. A record without a promise for binary32 | 30 min |
| Locally, at the closure | The program of the reference with its own checks again, compared with the data file | 15 min |

<a id="faults"></a>
## Gates

| Gate | Evidence |
| --- | --- |
| Each of parts 1 and 2 | Tests of the part and of the code it changes, in every build configuration, kernel Haswell. [Same output](#same-output) of all programs over all regression and sample inputs before and after the part, without the new keys; for part 2 also with `atoms`. No reference value is made again. Review, judgement, one passed CI run started by hand, acceptance by the owner |
| Planted faults, one at a time in a copy | Part 1: $2\ell+1$ left out in [`ATD-EQ-003`](../formulation/scf/atomic-densities.md#atd-eq-003), found by `atomic-density-solution`. Part 2: eight images for every quartet, found by `integrals-coulomb-exchange`; the joining of two pairs without $q$, found by `integrals-ordered-sums`. Part 3: the decision for single pairs of shells in place of their classes, found by the symmetry of the omitted set |
| Part 3 | Formulation and limits reviewed before the code. At fixed densities the differences of $\mathcal J$, $\mathcal K$, residual and energy against their estimates; one omitted set for all matrices; change of phase; the last two evaluations complete; same state and energy as without screening on small molecules |
| Part 4 | RHF in binary64, spherical, default cutoff, $\tau_E=10^{-9}$, $\tau_g=10^{-8}$ hartree, `atoms`, `direct`, no screening, against [Yanai et al. (2004)](../references/bibliography.md#yanai-2004) within $10^{-6}$ hartree: N2, HF and BH at 2.068, 1.7328 and 2.3289 bohr in aug-cc-pVTZ and aug-cc-pVQZ, tables II and III, p. 6685; benzene at C–C 1.3862 and C–H 1.0756 angstrom in aug-cc-pVTZ, table IV, p. 6686. Benzene in aug-cc-pVQZ is calculated once and compared, without a limit. Recorded: rank, smallest overlap eigenvalue, residual, steps, memory, time, and the occupations of the core start for aug-cc-pVTZ. Geometry, conversion and thresholds are not fitted. Outside the CI: minutes, tens of minutes and hours |
| Closure of M23 | The [exit criteria](../../ROADMAP.md#exit-criteria), whole suites in every configuration, CI with the long tests, all examples of the manual |

## Owner acceptance

Decided: the [scope](../notes/scf/m23-larger-bases-notes.md#owner-decisions-2027-01-02) of 2027-01-01 and 2027-01-02. To be accepted with the documents:

1. the four parts, with these limits and tests;
2. the start: our own rule for the electrons of an atom, fractional occupations, and an end of the run with an error if an atom does not converge;
3. the direct calculation: the same bits for every number of workers, and a direct and a stored run that can differ in the last digits;
4. the evidence for aug-cc-pVDZ without a published Hartree–Fock energy.
