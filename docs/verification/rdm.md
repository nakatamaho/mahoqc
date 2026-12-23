# Verification of the reduced density matrices

Plan for M8, accepted by the owner on 2026-12-23. Part A is implemented, reviewed
and corrected; its results are in the [record](#record-part-a) and the
[corrections](#record-part-a-fixes), and no other result is claimed. The plan covers the [derivation](../derivations/rdm/rdm.md), the
[formulation](../formulation/rdm/rdm.md) and the
[design parts A–F](../design/rdm.md#implementation-parts). Results will be recorded
per part, separately for source fidelity, mathematical correctness and
implementation correctness, following the [verification rules](README.md).

<a id="source-fidelity"></a>
## Source fidelity

Pages and equations read are in the [notes](../notes/rdm/m8-rdm-notes.md#sources-consulted),
the conversion of each source to [`NOT-EQ-010`](../formulation/notation.md#not-eq-010)
in the [table](../notes/rdm/m8-rdm-notes.md#convention-conversion). No MahoQC equation
is taken from a printed closed form.

The review and the judgement of 2026-12-23 read part of the cited pages again
([record](../provenance/derivation-map.md#reduced-density-matrices-m8)). Open for part F: a second
reading of the remaining pages; the primary sources of T2' have not been seen.

<a id="mathematical-checks"></a>
## Mathematical checks

[`tools/symbolic/verify_rdm.py`](../../tools/symbolic/verify_rdm.py) (part A) verifies the
[transformations](../derivations/rdm/rdm.md#transformations-and-checks)
RDM-TR-001 to RDM-TR-007 in exact arithmetic. It names source and target
equations and assumptions, and requires differences to vanish exactly; an
approximate check is labelled as one.

- **Local identities.** [`RDM-EQ-108`](../derivations/rdm/rdm.md#rdm-eq-108),
  [`RDM-EQ-112`](../derivations/rdm/rdm.md#rdm-eq-112) and the operator form of
  [`RDM-EQ-115`](../derivations/rdm/rdm.md#rdm-eq-115) contain at most six distinct spin
  orbitals. The program covers every coincidence pattern of the indices and the
  action on **every** state of six modes, not diagonal elements only. This proves
  them for any number of orbitals: relabelling modes keeps the anticommutation
  rules, and with the modes used placed first the operators act as on their own
  Fock space times the identity on the others.
- **Everything else is finite evidence.** Summed identities, sampled elements and
  positivity on examples are proved only for the sizes run and are labelled so.
- **T2'.** The full quadratic form of [`RDM-EQ-116`](../derivations/rdm/rdm.md#rdm-eq-116)
  is compared with [`RDM-EQ-021`](../formulation/rdm/rdm.md#rdm-eq-021) for a state with
  a nonzero border term. Positivity alone is not enough, since a zero border can
  pass it.
- **Positivity** uses an exact $LDL^{\dagger}$ factorization.

<a id="independent-verifier"></a>
## Independent verifier

[`tools/reference/rdm-oracle.py`](../../tools/reference/rdm-oracle.py) uses the Python standard library, and `mpmath` where
non-rational numbers occur; no NumPy. It represents a determinant by a bit pattern,
applies creation and annihilation operators **one at a time** as in
[`NOT-EQ-011`](../formulation/notation.md#not-eq-011) and sums the overlaps. It uses no
string ranks, no phase formula of [`RDM-EQ-004`](../formulation/rdm/rdm.md#rdm-eq-004), no packing
and no matrix products. It also forms the condition matrices from their operator
definitions, never from the closed forms.

- **Exact set.** Integer coefficient vectors, compared with the C++ result for every
  type; the numbers are chosen small enough to be exact in binary32. Vectors here
  are not normalized: every constant term is multiplied by $\langle\Psi|\Psi\rangle$, or
  the library routine under test is one that has no constant term.
- **End to end.** The `ci_integrals` side-car of a run and its reported leading data feed
  the existing [M7 verifier](ci.md), which returns its own eigenvector in high
  precision and the complete spectrum of the block. Elements are compared under the
  [rules between runs](#precision).

Each fixture records its input, seed, precision, provenance and the command that
regenerates it.

<a id="analytic-cases"></a>
## Analytic cases

| Case | Expected | Verifies |
| --- | --- | --- |
| One determinant, closed shell and high-spin | Zeros and signed ones; all orders | [`RDM-EQ-014`](../formulation/rdm/rdm.md#rdm-eq-014) |
| One electron | $\gamma=c^{\ast}c^{T}$; orders 2 to 4 exactly zero; for $k=2$ partial trace and factor both zero | [`RDM-EQ-002`](../formulation/rdm/rdm.md#rdm-eq-002), [`RDM-EQ-007`](../formulation/rdm/rdm.md#rdm-eq-007) |
| One electron, $c=(1,\mathrm i)/\sqrt2$ | Occupied eigenvector $c^{\ast}$, natural orbital $c$; compare the projector $cc^{\dagger}$, not a phase | [`RDM-EQ-016`](../formulation/rdm/rdm.md#rdm-eq-016) |
| One spin exhausted; $k>N$; $k>2n_{\mathcal A}$ | Exact zero blocks; no tuple at all gives length zero | [`RDM-EQ-002`](../formulation/rdm/rdm.md#rdm-eq-002), [`RDM-EQ-024`](../formulation/rdm/rdm.md#rdm-eq-024) |
| Two electrons, two orbitals, $c_1\lvert1\bar1\rangle+c_2\lvert2\bar2\rangle$ | Occupations $2\lvert c_1\rvert^2,2\lvert c_2\rvert^2$; $\Gamma^{1\alpha,1\beta}_{2\alpha,2\beta}=c_1^{\ast}c_2$ | Phases, natural occupations |
| Triplet pair at projections 1, 0, −1 | Equal spin-summed matrices, different spin blocks | [`RDM-EQ-008`](../formulation/rdm/rdm.md#rdm-eq-008) |
| Completely filled active space | All conditions known; Q is an existing zero block with minimum zero, not null | [`RDM-EQ-017`](../formulation/rdm/rdm.md#rdm-eq-017) |
| CIS singlet of one excitation | One occupation pair (1, 1), the others 0 or 2 | [`RDM-EQ-016`](../formulation/rdm/rdm.md#rdm-eq-016) |

<a id="invariances"></a>
## Invariances and expectation values

| Check | Where | What it detects |
| --- | --- | --- |
| Traces per spin block | executable and tests | Normalization, missing strings |
| Partial traces, all steps, each spin and summed | executable and tests | Phases, packing, consistency of orders |
| Energy | executable and tests | Index pairing of $\gamma$ and $\Gamma$ with integrals |
| Two forms of the spin against M7 | executable and tests | Mixed-spin block, spin sum |
| $\gamma$, $1-\gamma$, P, Q, G | executable and tests | Signs. P is a Gram matrix by construction and is weak evidence |
| T1, T2, T2' | option and tests | Signs and pairings not seen by Q and G |
| $\langle\hat H'^2\rangle$ against $\lVert\hat H'\Psi\rVert^2$ from the verifier | tests | Independent content of orders 3 and 4 |
| $\langle\hat H'^2\rangle$ against the terms of [`RDM-EQ-025`](../formulation/rdm/rdm.md#rdm-eq-025) | tests | End-to-end check: zero leakage for CASCI and full CI and for a complete two-electron CISD space; a four-electron CISD fixture with nonzero leakage |
| $\langle\hat A^{\dagger}\hat A\rangle$ against the M7 angular momentum | tests, linear molecule and atom | Off-diagonal elements |
| Spin exchange at $\mathcal M_S=0$ | tests | [`RDM-EQ-009`](../formulation/rdm/rdm.md#rdm-eq-009) |
| Orbital rotation of integrals and vector in a full space | tests | Covariance; eigenvalues unchanged |
| Labels on and off | tests | Selection rule [`RDM-EQ-005`](../formulation/rdm/rdm.md#rdm-eq-005) |
| Transition matrix: exchange of states, trace against overlap, singlet–triplet spin sum, pairs across labels with unequal root counts | tests | [`RDM-EQ-003`](../formulation/rdm/rdm.md#rdm-eq-003), [`RDM-EQ-008`](../formulation/rdm/rdm.md#rdm-eq-008) |

Traces, contraction, energy and conditions of orders 1 and 2 cannot see every error in
orders 3 and 4: an error with zero contraction passes them. Elementwise comparison
with the verifier and $\langle\hat H'^2\rangle$ carry that weight.

<a id="precision"></a>
## Precision and tolerances

**Rounding checks in one run** use the [design rules](../design/rdm.md#thresholds),
measured for binary32, binary64, binary128 and MPFR(256). The table recorded here
before the limits are frozen has, per check, type and regime: the largest clean
defect, the smallest defect of a relevant planned fault, the scale, the chosen rule
or `not_decisive`, and the faults that the check cannot see together with the test
that does. P is blind to most faults by construction and calibrates nothing. A limit
is not raised to make a case pass without a stated cause.

**Comparisons between runs** use [`RDM-EQ-023`](../formulation/rdm/rdm.md#rdm-eq-023),
which holds for one isolated root of one Hamiltonian:

- $g$ is the least distance of the computed Ritz value from the rest of the
  spectrum of its label, with multiplicities and **all spins**. It comes from the
  verifier's complete spectrum or from another certified lower bound. Returned
  roots do not give it, and asking for more of them is not a certificate. The
  fixture records source, uncertainty and the lower bound used.
- Against an exact target one bound applies; between two approximations of the same
  target the two bounds and the arithmetic errors are added.
- Another Hamiltonian or orbital set needs an alignment of orbital subspaces and
  a separate allowance.
- Without a certified separation there is no elementwise comparison, only
  invariants and sums over a complete isolated cluster. One returned root is no
  proof of isolation.

<a id="mutations"></a>
## Mutation plan

Each mutation is applied to a scratch copy and must fail at least one named test:

1. drop one parity count of the string phase, for each spin;
2. use $N_{\alpha}$ instead of $N_{\alpha}-k_{\alpha}$ as a partial-trace factor, or divide by a zero factor;
3. exchange lower indices in the energy formula, or omit the factor one half;
4. restrict intermediate strings by the CI model rule (must fail for CISD);
5. transpose the packed triangle (seen by the complex instantiation) and shift a block
   offset by one;
6. omit the last row chunk, the last tile, or the scatter of one label;
7. change each sign in Q, G, T1, T2 and the border of T2', and halve or drop the border;
8. treat $K\cap A\ne\varnothing$ as nonzero;
9. swap bra and ket of a transition matrix, and take one space for both states;
10. charge one array less to the memory limit, in particular the columns retained
    from earlier labels;
11. rename one density file before the last check;
12. omit the conjugation of the natural orbital coefficients;
13. report a `not_decisive` check as passed.

<a id="executable-cases"></a>
## Edge and failure cases

Run through the executable unless stated:

| Case | Expected |
| --- | --- |
| $\mathcal M_S<0$; $N=1$ at order 2; one spin exhausted; $k>N$; $k>2n_{\mathcal A}$ | Valid output; exact zeros; null only for empty spectra |
| `"all"` labels with unequal root counts and transitions; $R=1$ | Pairs across labels; empty `transitions` array |
| A later solve whose peak depends on columns of earlier labels | Refused one byte below the charge (planner test); MiB boundary in the executable |
| Second root fails; last transition fails (injected, library or driver test) | Null results, no new final file, earlier files of the same names unchanged, no `.partial-*` left |
| A late rename fails (injected) | [Per-file rule](../design/rdm.md#publication): completed renames stay, pending files are removed |
| Several invalid inputs at once | The first in the [order](../design/rdm.md#failure-order) |
| binary32 case without separation | `not_decisive`, warning, exit status 0, all values and files present |
| Different sufficient memory limits | Equal numerical members and side-car bytes; the echoed limit differs |
| No `ci.density` | Byte-identical M7 output |

<a id="regression-cases"></a>
## Regression cases

`regressions/M000008/`, using existing geometries. References hold invariants
that do not depend on orbital or root signs: natural occupations, lowest
eigenvalues, Frobenius norms, energies, spins, and traces.

| Case | Purpose |
| --- | --- |
| `density-fci-water` | Full CI, orders 1–4, `three_index`, packed files |
| `density-cisd-water`, `density-cis-ammonia` | Truncated spaces, excited roots |
| `density-casci-water` | Inactive orbitals, two roots, transitions |
| `density-fci-labels` | `"all"` labels, unequal root counts, transitions across labels |
| `density-fci-o2` | ROHF triplet reference, projections 1 and 0 |
| `density-cisd-oh` | ROHF class-sector space, odd electron count |
| `density-precision` | A small case for all scalar types; `not_decisive` where the calibration says so |
| `density-errors` | Every error of the [table](../design/rdm.md#errors) |

All M7 cases run unchanged. Degenerate roots are avoided or represented by energies
and traces only. Regressions are change detectors, not verification evidence. Long
order-4 cases must respect the [run-time rule](README.md#test-run-time).

<a id="samples"></a>
## Samples

`samples/M000008/`: `density-fci-water` (default output), `density-casci-water`
(excited root, transitions, files) and `density-cisd-water-order4`. The README explains
one packed element and one spin-summed element by hand.

<a id="external-rdm"></a>
## Black-box comparison with PySCF

Offline tool, not part of CTest, following the
[M7 comparison](ci.md#external-ci) in system, basis, branch matching and limits.
Only the published user documentation is used; the source, docstrings read from
installed files, and internal tests are not opened.

Compared for full CI and CASCI water and full CI of the O2 triplet: natural
occupations, the spin-summed 1- and 2-RDM and energies. Orbital subspaces are matched,
not only signs, where a degenerate level allows a rotation. The lowest eigenvalues
of Q and G need spin blocks, which spin-summed matrices do not supply in general;
they are compared only if the documentation gives spin-resolved matrices or an
independently justified reconstruction exists. Otherwise they are omitted and the
limitation is stated.
RHF CISD uses the ordinary determinant space and is included if the documentation
offers its density matrices; ROHF CISD is not compared, as in M7.

**To be confirmed before the comparison is written; nothing here is assumed:**

- the index order and normalization of the external 1- and 2-RDM as documented;
- whether spin-resolved matrices are documented, and in which spin order;
- whether orders 3 and 4 are documented for users, and their operator order;
- whether 1-particle transition matrices are documented, and which state is the bra.

If the documentation leaves an order open, the comparison is limited to quantities
that do not depend on it, and a gap in orders 1 or 2 is reported to the owner
([owner decision 3](../notes/rdm/m8-rdm-notes.md#open-questions)). The order is not to be
inferred by trying permutations until the numbers agree. Limits are fixed and recorded here before the first run;
they must account for the two independently converged orbital sets and for the
first-order sensitivity [`RDM-EQ-023`](../formulation/rdm/rdm.md#rdm-eq-023).

<a id="implementation-acceptance"></a>
## Implementation acceptance

Every part runs its own tests, and the tests of any existing code it changes, once in
each of the four build configurations, the repository checks and its mutations. A part
that changes the code of existing programs shows unchanged M7 outputs. The whole suites
run at closure.

<a id="record-part-a"></a>
## Implementation record, part A

2026-12-23. The results of this section up to the
[corrections](#record-part-a-fixes) are those of the code before its review. Module [`rdm`](../../modules/rdm), the
independent verifier and the exact checks. Nothing here concerns matrices built from
CI vectors: construction, tolerances and their calibration belong to later parts.

**Mathematical correctness.** `verify_rdm.py` (CTest `symbolic-rdm`) finds every
difference exactly zero.

| Transformation | Universal: every coincidence pattern, 64 states of six modes | Finite evidence |
| --- | --- | --- |
| RDM-TR-001 | Antisymmetry of annihilators | String form at orders 1 to 4 for all electron counts of three orbitals and a truncated set; selection by spin and label; exchange of bra and ket |
| RDM-TR-002 | | Traces and partial traces at orders 1 to 4 for all electron counts of three orbitals, including a zero factor; spin sums of a triplet; vanishing singlet–triplet spin sum; spin exchange |
| RDM-TR-003 | Products of two one-electron operators (15 patterns); [`RDM-EQ-108`](../derivations/rdm/rdm.md#rdm-eq-108) (15 patterns) | Energy, both spin forms, one-body squares, squared Hamiltonian; the leakage terms for four spaces without and two with leakage |
| RDM-TR-004 | [`RDM-EQ-112`](../derivations/rdm/rdm.md#rdm-eq-112) (15 patterns); the operator forms of T1 and T2 (203 patterns); the border | Full quadratic forms of P, Q, G, T1 and T2' with a nonzero border; exact inertia of all conditions; a doubled border is not positive |
| RDM-TR-005 | | One determinant at orders 1 to 4, inactive orbitals, conjugation of natural orbitals |
| RDM-TR-006 | | The bound for 24 vectors with known rational spectrum |
| RDM-TR-007 | | Positions for $n\le5$, addresses for $n\le4$, orders 1 to 4 |

**Implementation correctness.** The [fixture](../../modules/rdm/tests/data/rdm-fixture.txt)
holds 16 states, ten real and six complex. Its elements, traces, energies and matrices
are integers exact in binary32. Its `lowest` records are not: they are numerical
eigenvalues from `mpmath` with 50 decimal working digits, written with at most 40
significant digits, and as zero below $10^{-40}$ in magnitude. The header records seed,
provenance and the command that regenerates it.
CTest `rdm-oracle-fixture` recomputes it. `rdm-density` (`rdm-density-mpfr` for MPFR)
requires **equality** for elements, traces, partial traces with their factors, spin
sums, energies, both spin forms, transition matrices and the matrices of P, Q, G, T1
and T2', in every enabled real type for the real states and in `std::complex<double>`
for all states. T2 is compared with the leading part of T2'. Lowest eigenvalues and
natural orbitals are compared within $64\,d\,\varepsilon\max(1,\lVert M\rVert_F)$ for
dimension $d$, the form of the backward error of the eigensolver; this is a test
allowance, not a tolerance of the program. This comparison is numerical and proves no
positivity; the exact statement for the examples is the $LDL^{\dagger}$ inertia of
`symbolic-rdm`. `rdm-packed` compares the index map with
sorted tuples for $n\le5$ and all orders, and checks the refusal of sizes out of
range. `rdm-module-boundaries` checks the dependencies on `core` and `linalg` in the
target graph and in the includes.

The [analytic cases](#analytic-cases) are covered by the states of the fixture and by
direct checks, except that [`RDM-EQ-014`](../formulation/rdm/rdm.md#rdm-eq-014) is
evaluated as a determinant at order 2 only; orders 3 and 4 of the determinants are
compared with the verifier.

**Mutations**, each on a scratch copy; numbers are those of the [plan](#mutations):

| Mutation | Failing test |
| --- | --- |
| 2: factor $N_\alpha$; division by the factor | `rdm-density` |
| 3: lower indices exchanged in the energy; factor one half omitted | `rdm-density` |
| 5: packed triangle transposed (first seen by the complex instantiation) | `rdm-density` |
| 5: block offset shifted by one; `element` with a wrong block offset | `rdm-packed`, `rdm-density`; `rdm-density` |
| 7: every sign in Q (5), G (2), T1 (4) and T2 (6) | `rdm-density` |
| 7: border of T2' negated, halved, dropped; its rows reversed | `rdm-density` |
| 12: natural orbital coefficients not conjugated | `rdm-density` |
| `element` without the row sign; without any sign | `rdm-density` |
| Label product by OR; label of a created operator omitted | `rdm-density` |
| Constant of the first spin form; one half of the second; norm replaced by one in T1 | `rdm-density` |

In the first run two sign changes in Q survived. Both stood in terms with
$\delta_{PS}$, which cannot occur for increasing pairs in the evaluated triangle; the
unreachable code was removed. Mutations 1, 4, 6, 8 to 11 and 13 concern later parts.

**Test runs**, 2026-12-23, on a shared host, `ctest -j2`, all on the code before the
review; none of them is a run of the corrected code. The build logs of these runs contain no compiler warning. No test failed in them.

| Build configuration | Tests run | Passed | Wall time |
| --- | --- | ---: | ---: |
| GCC, Debug, sanitizers | Whole suite without `regression:*` | 247 of 247 | 4629 s |
| Clang, Release | Whole suite without `regression:*` | 247 of 247 | 700 s |
| GCC, Debug, sanitizers, binary128, MPFR | `ctest -R rdm` | 6 of 6 | 7 s |
| GCC, Release, binary128, MPFR | `ctest -R rdm` | 6 of 6 | 6 s |

The two whole suites ran before the owner's rule of 2026-12-23 that a part runs only
its own tests and the tests of existing code it changes. In the two configurations with
MPFR the whole suites were started, stopped on purpose and count as nothing: the tests
of the other modules were **not** run there with this part. Part A changes no existing
code. Later parts and all fixes run their own tests only, as stated under
[implementation acceptance](#implementation-acceptance); the whole suites run at
milestone closure.

Wall time of each test in seconds, in the order of the configurations above:

| Test | GCC Debug | Clang Release | GCC Debug, MPFR | GCC Release, MPFR |
| --- | ---: | ---: | ---: | ---: |
| `rdm-packed` | 0.23 | 0.02 | 0.15 | 0.02 |
| `rdm-density` | 1.46 | 0.06 | 1.80 | 0.39 |
| `rdm-density-mpfr` | not built | not built | 4.95 | 0.59 |
| `rdm-module-boundaries` | 0.06 | 0.10 | 0.04 | 0.08 |
| `rdm-oracle-fixture` | 23.05 | 5.59 | 5.28 | 5.67 |
| `symbolic-rdm` | 2.21 | 2.90 | 2.30 | 2.66 |

The times depend on the load of the host. All are below the 30 s of the
[run-time rule](README.md#test-run-time).

<a id="record-part-a-fixes"></a>
### Corrections after the review

Criteria, fixed before the corrections were written:

| Subject | Criterion | Test |
| --- | --- | --- |
| Finite check of [`RDM-EQ-017`](../formulation/rdm/rdm.md#rdm-eq-017) | Three orbitals, so that every term of Q occurs with a nonzero element; without the terms $\delta_{PS}\gamma^{R}_{Q}$ and $\delta_{QR}\gamma^{S}_{P}$ the full quadratic form differs | `symbolic-rdm` |
| Partial-trace defect that is not finite | An infinity and a NaN are both returned, in the real and, for complex scalars, in the imaginary part | `rdm-density`, `rdm-density-mpfr` |
| Moves of both containers | Construction, assignment over another matrix and to itself; the destination has the content, labels and element access of the source; the source has no orbitals, electrons, labels or elements, and refuses every orbital | `rdm-density`, `rdm-density-mpfr` |
| `labels()` | Not available for a temporary, constant or not; available for a constant object | compile time, `rdm-density` |
| Element access of the container | Every pair of canonical tuples for $n\le5$ and orders 1 to 4 finds the element whose address follows from sorted tuples, in both orders of row and column, and so does the checked position; elements between blocks are zero | `rdm-packed` |
| Sizes, electron counts, exact traces | Refusal before any arithmetic with an invalid argument, seen by the sanitizer; zero for an exhausted spin even when the other coefficient does not fit; an error for a nonzero trace that does not fit | `rdm-packed`, `rdm-density` |

**Before the corrections.** The review ran the existing `rdm` tests once in each of the
four configurations; all passed. It found no wrong number, sign or conjugation. These
runs are history, not evidence for the corrected code.

**Finite checks of RDM-TR-004.** With three orbitals the matrices have the dimensions
15 (P), 15 (Q), 36 (G), 20 (T1) and 96 (T2', of which 6 border rows), for each of the
electron counts (1, 1), (2, 1), (1, 0) and (2, 2), with three random complex vectors
each. The random numbers of the later checks change with this; all 35 checks pass
and their printed names and counts are unchanged. With both terms $\delta_{PS}$ and
$\delta_{QR}$ removed from the formula of Q, the checks of the full quadratic forms and
of the inertia fail; the same fault passed with two orbitals.

**Test runs** of the corrected code, 2026-12-23, GCC, Debug, sanitizers, binary128, MPFR,
shared host, `ctest -j2`: the five tests below, all passed, none skipped, no sanitizer
diagnostic and no compiler warning. The program for the fixture reproduces the committed
file byte for byte.

| Test | Wall time in s |
| --- | ---: |
| `rdm-packed` | 0.31 |
| `rdm-density` | 1.08 |
| `rdm-density-mpfr` | 2.52 |
| `rdm-oracle-fixture` | 4.07 |
| `symbolic-rdm` | 5.21 |

**Final runs** of the corrected code, 2026-12-23, made by the orchestrating agent
(Claude Code): `ctest -R rdm -j2` once in each build configuration. All tests passed,
none was skipped, and the builds gave no compiler warning. Wall time in seconds:

| Test | GCC Debug | Clang Release | GCC Debug, MPFR | GCC Release, MPFR |
| --- | ---: | ---: | ---: | ---: |
| `rdm-packed` | 0.33 | 0.02 | 0.31 | 0.02 |
| `rdm-density` | 0.77 | 0.04 | 1.14 | 0.16 |
| `rdm-density-mpfr` | not built | not built | 2.61 | 0.34 |
| `rdm-module-boundaries` | 0.03 | 0.03 | 0.04 | 0.03 |
| `rdm-oracle-fixture` | 4.02 | 4.14 | 3.96 | 4.35 |
| `symbolic-rdm` | 5.30 | 5.22 | 5.24 | 5.00 |

**Mutations of the corrections**, one fault at a time on scratch copies built with the
sanitizers, after a clean baseline:

| Mutation | Result |
| --- | --- |
| Defect returned only through the maximum | `rdm-density`, `rdm-density-mpfr` fail |
| Move construction or assignment of a density matrix: source keeps orbitals or electrons; destination misses order, labels, offsets, tuple counts or (assignment) binomial table; assignment without the self check (14 faults) | `rdm-density`, `rdm-density-mpfr` fail |
| Moves of a transition matrix: source keeps orbitals or electrons; assignment misses a block (5) | `rdm-density`, `rdm-density-mpfr` fail |
| `labels()` available for a constant temporary; for every temporary (2) | The static assertion in `test_density.cpp` fails |
| `element` alone: place of beta, factor of the beta position, row, offset of the last block at order 4 (4) | `rdm-packed` fails; the last fault passes `rdm-density` |
| Sign of the one-particle term of T1 | `rdm-density`, `rdm-density-mpfr` fail |
| Order checked after `order + 1` | `rdm-packed` fails by the sanitizer: signed overflow |
| Number of orbitals not checked in `block_offset` | `rdm-packed` fails |
| Electron counts not checked in `spin_squared_summed` | `rdm-density`, `rdm-density-mpfr` fail |
| `exact_block_trace` without the early zero; without the check of negative counts (2) | `rdm-packed` fails |

Two of the 34 faults survive, and neither changes the behavior seen through the public
interface: the offsets of a moved-from density matrix not cleared, since `element` refuses
every orbital first and `block` does not read them; and the transition assignment without
its self check, since each member is safe under self-assignment.

The checked sums of the condition blocks cannot be reached by a test of ordinary size. In
scratch copies whose counters start at the largest `Index`, the block dimension, the
border count and the local border count each give `unsupported`; with plain additions
instead, the sanitizer reports a signed overflow in each.
