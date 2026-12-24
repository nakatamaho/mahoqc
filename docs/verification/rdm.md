# Verification of the reduced density matrices

Plan for M8, accepted by the owner on 2026-12-23. Part A is implemented, reviewed
and corrected; its results are in the [record](#record-part-a) and the
[corrections](#record-part-a-fixes). Part B is implemented, reviewed
and corrected ([record](#record-part-b), [corrections](#record-part-b-fixes), [calibration](#calibration-results-b)). Part C is implemented, reviewed
and corrected ([record](#record-part-c), [corrections](#record-part-c-fixes), [calibration](#calibration-results-c)). Part D is implemented, reviewed
and corrected ([record](#record-part-d), [corrections](#record-part-d-fixes), [calibration](#calibration-results-d)). Part E is implemented, reviewed
and corrected ([record](#record-part-e), [corrections](#record-part-e-fixes)). Part F is reviewed, judged
and corrected on 2026-12-24 ([record](#record-part-f), [corrections](#record-part-f-fixes)). M8 was accepted by the owner and closed on 2026-12-24 ([closure run](#closure-run)). The plan covers the [derivation](../derivations/rdm/rdm.md), the
[formulation](../formulation/rdm/rdm.md) and the
[design parts A–F](../design/rdm.md#implementation-parts). Results are recorded
per part, separately for source fidelity, mathematical correctness and
implementation correctness, following the [verification rules](README.md).

<a id="source-fidelity"></a>
## Source fidelity

Pages and equations read are in the [notes](../notes/rdm/m8-rdm-notes.md#sources-consulted),
the conversion of each source to [`NOT-EQ-010`](../formulation/notation.md#not-eq-010)
in the [table](../notes/rdm/m8-rdm-notes.md#convention-conversion). No MahoQC equation
is taken from a printed closed form.

The review and the judgement of 2026-12-23 read part of the cited pages again
([record](../provenance/derivation-map.md#reduced-density-matrices-m8)). On 2026-12-24 a separate AI reader (Pi, GPT-6.3 Astra; not a
human) compared rendered page images of the cited MEST sections and all seven papers with the M8 documents
([scope](../notes/rdm/m8-rdm-notes.md#second-reading)). Qualifications of the source comparisons followed; no equation changed.
Erdahl gives restricted classes of squares, not the matrices used here. The conditions on two particles are necessary; that they hold does not prove
representability. The primary sources of T2' have not been seen.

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

<a id="invariances-status"></a>
Where each row is tested after part E. "Tests" in the table above are those here. The tests `rdm-executable-*` run
`mahoqc-ci` ([record](#record-part-e), [corrections](#record-part-e-fixes)).

| Row | Test | Remaining |
| --- | --- | --- |
| Traces per spin block | `rdm-ci-density` and `-mpfr`: exact for integer states, solver states within the limits; `rdm-density` for the fixture; `rdm-executable-files` from the files of orders 1 to 3 of H3 and 1, 2, 4 of LiH | none |
| Partial traces | the same; from the files only between adjacent orders that were written (1–2–3 of H3, 1–2 of LiH) | none |
| Energy | `rdm-ci-density`, against the eigenvalue of the solver; `rdm-executable-files`, from the files of the matrices and of the integrals | none |
| Two forms of the spin | `rdm-ci-density`, against M7; the check `spin` of the executable | none |
| $\gamma$, $1-\gamma$, P, Q, G | `rdm-ci-density`: P, Q, G of solver states; `rdm-ci-states-oracle`: the same elementwise; `rdm-ci-calibration`: $1-\gamma$; $\gamma$ only through the occupations in `rdm-ci-states`; `rdm-executable-oracle`: the lowest eigenvalue of every block of all five, with $\gamma$ and $1-\gamma$ from separate operators | none |
| T1, T2, T2' | `rdm-ci-states-oracle` elementwise and lowest eigenvalues; `rdm-ci-states` for the other types; `rdm-executable-oracle`: lowest eigenvalue of every block with `three_index` | none |
| $\langle\hat H'^2\rangle$ against $\lVert\hat H'\Psi\rVert^2$ | `rdm-ci-oracle` | none |
| $\langle\hat H'^2\rangle$ against [`RDM-EQ-025`](../formulation/rdm/rdm.md#rdm-eq-025) | `rdm-ci-density` | none |
| $\langle\hat A^{\dagger}\hat A\rangle$ against M7 | `rdm-ci-states`, `angular_momentum`: two p shells of an atom and two $\pi$ pairs of a line, model integrals; `rdm-executable-molecules`: $\Lambda^2$ of LiH | none |
| Spin exchange at $\mathcal M_S=0$ | `rdm-ci-density`, orders 1 to 4 | none |
| Orbital rotation | `rdm-ci-states`, `rotation`: orders 1 to 4, occupations, lowest eigenvalues of all conditions, energy | none |
| Labels on and off | `rdm-ci-density`; the selection rule of transitions in `rdm-ci-states` | none |
| Transition matrix | `rdm-ci-states`, `exact_transitions`, `opposite_parity`, `solved_pairs`; `rdm-ci-states-oracle` elementwise; `rdm-executable-oracle`: the `transitions` array and files; `rdm-executable-failures`: columns that are not orthogonal, a spin without electrons | none |

The end-to-end path of the [verifier](#independent-verifier) is `rdm-executable-oracle`. The
[regression cases](#regression-cases), [samples](#samples) and [black-box comparison](#external-rdm) are in the [record of part F](#record-part-f). Left
for the closure: see the [list](#closure-open).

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
| Second root fails; last transition fails (injected, library or driver test) | An error document without `results`, no new final file, earlier files of the same names unchanged, no `.partial-*` left |
| A late rename fails (injected) | [Per-file rule](../design/rdm.md#publication): completed renames stay, pending files are removed |
| Several invalid inputs at once | The first in the [order](../design/rdm.md#failure-order) |
| binary32 case without separation | `not_decisive`, warning, exit status 0, all values and files present |
| Different sufficient memory limits | Equal numerical members and side-car bytes; the echoed limit differs |
| No `ci.density` | Byte-identical M7 output |

<a id="regression-cases"></a>
## Regression cases

[`regressions/M000008/`](../../regressions/M000008/README.md), using existing geometries; results in the [record](#record-part-f). References hold invariants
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
| `density-errors` | Every error of the [table](../design/rdm.md#errors) that an input alone can cause; the others are in the [executable tests](#record-part-e) |

The M7 cases are not changed. A degenerate root is avoided or represented by its energy, spin, traces, discrete data
and check states; its occupations, eigenvalues and norms are not compared. The
[harness](../design/regression-harness.md#density-checks) must also detect, with matching checksums where a file changes:

- a removed, repeated or wrongly identified record of applied limits, also in a scalar type with empty arrays;
- a removed or repeated `contraction_defects` record, a `passed` value outside its limit, a limit that is not the listed one,
  a value or limit where null is required and the reverse, a repeated label, a `not_decisive` check without its warning;
- a pair file with the elements of another pair, a shift of the norm from one spin to the other, a state file of opposite sign;
- a norm just outside the tolerance, for norms of zero, below one and above one.

It must accept another rounding defect with its copy, a lowest eigenvalue that is negative within its limit, the opposite sign of a pair, and
different occupations of a degenerate root. Regressions are change detectors, not verification evidence. Long
order-4 cases must respect the [run-time rule](README.md#test-run-time).

<a id="samples"></a>
## Samples

[`samples/M000008/`](../../samples/M000008/README.md): `density-fci-water` (default output), `density-casci-water`
(excited root, transitions, files) and `density-cisd-water-order4`. The README of `density-casci-water` explains
one packed element and one spin-summed element by hand.

<a id="external-rdm"></a>
## Black-box comparison with PySCF

Offline tool [`compare-rdm.py`](../../tools/blackbox/compare-rdm.py), not part of CTest, following the
[M7 comparison](ci.md#external-ci) in system, basis, branch matching and limits.
Only the published user documentation is used; the source, docstrings read from
installed files, and internal tests are not opened.

Compared for full CI and CASCI water and full CI of the O2 triplet: natural
occupations, the spin-summed 1- and 2-RDM and energies. Orbital subspaces are matched,
not only signs, where a degenerate level allows a rotation. The lowest eigenvalues
of Q and G need spin blocks, which spin-summed matrices do not supply in general;
the documentation gives spin-resolved matrices for full CI and CASCI, so they are compared there and
omitted for CISD.
RHF CISD uses the ordinary determinant space and is included, spin-summed; ROHF CISD is not compared, as in M7.

<a id="external-rdm-documentation"></a>
**The four points, answered from the published documentation only** (PySCF 2.15 pages, accessed 2026-12-24, before
the tool was written). FCI API:
[pyscf.fci](https://pyscf.org/pyscf_api_docs/pyscf.fci.html), `direct_spin1` and `rdm`; CISD API:
[pyscf.ci](https://pyscf.org/pyscf_api_docs/pyscf.ci.html), `cisd`; user guide:
[CI](https://pyscf.org/user/ci.html); active space: [pyscf.mcscf](https://pyscf.org/pyscf_api_docs/pyscf.mcscf.html).
There is no separate page for `fci.rdm` or a user page for FCI (both addresses gave 404).

| Point | Answer |
| --- | --- |
| Orders 1 and 2, index order and normalization | Determined. `make_rdm1`, `make_rdm12`: `1pdm[p,q]` is $\langle q^{\dagger}p\rangle$ and `2pdm[p,q,r,s]` is $\langle p^{\dagger}r^{\dagger}sq\rangle$, summed over spins, without a factor; in MahoQC notation $\bar\gamma^{q}_{p}$ and $\bar\Gamma^{pr}_{qs}$. The CISD page defines the same operators, but its energy formula for `make_rdm2` lacks the factor one half that the FCI page has. The operator definition is used, and the external trace must be $N(N-1)$ |
| Spin-resolved matrices | Determined. `make_rdm1s`: $\alpha\alpha$, $\beta\beta$. `make_rdm12s`: also $\alpha\alpha\alpha\alpha$, $\alpha\alpha\beta\beta$, $\beta\beta\beta\beta$ in the order `p,q,r,s`: the first pair is the first electron. Q and G are therefore compared. For CISD only spin-summed matrices are documented |
| Orders 3 and 4 | Determined for spin-summed matrices. The user guide calls `fci.rdm.make_dm123` with the kernel `FCI3pdm_kern_sf` and `make_dm1234` with `FCI4pdm_kern_sf`, then `reorder_dm123` or `reorder_dm1234`; the result is `dm3[p,q,r,s,t,u]` $=\langle p^{\dagger}r^{\dagger}t^{\dagger}usq\rangle$ and the corresponding order 4. For the spin-resolved functions `make_rdm123s` and `make_rdm1234s` the pages do not define the matrices of orders 3 and 4; they are not used |
| 1-particle transition matrices | Not determined. The first argument is the bra (`cibra`, `ciket`). The index order is contradictory: the API page gives $\langle q^{\dagger}p\rangle$ for `trans_rdm1`, the user guide `<0\| p^+ q \|1>` for the same function |

So the transition matrices are compared only through quantities that do not change when the matrix is transposed: the
singular values, and the symmetric part up to the sign of the pair. Which index is the creation index stays without
an external check; the [verifier](#independent-verifier) covers it. There is no gap in the state matrices of orders 1 or 2.

<a id="external-rdm-limits"></a>
**Limits fixed on 2026-12-24, before the first run. No relaxation on failure.** Systems: full CI of water, all
electrons, orders 1 to 4; CASCI (4,4) of water, two roots, orders 1 to 4 and the pair; full CI of the O2 triplet
at $\mathcal M_S=1$, orders 1 and 2; RHF CISD of water, orders 1 and 2. No core is frozen: the O2 regression freezes two
orbitals, and the documentation does not say how frozen orbitals enter the CISD matrices.

- Energies, HF, projectors, overlap and kinetic matrices: the [M7 limits](ci.md#external-ci) ($10^{-8}$ hartree,
  $10^{-7}$, relative $10^{-10}$).
- Alignment: $U=C_{\mathrm{MahoQC}}^{T}SC_{\mathrm{PySCF}}$ over the active orbitals transforms every external matrix. This
  covers signs, order and any rotation of a degenerate level, because each compared space (full, or CISD with its
  occupied space) is invariant under it. $\lvert U^{T}U-1\rvert\le10^{-7}$ elementwise.
- Isolation $g$: the least distance of the root from the rest of the **complete external spectrum** of the determinant
  space at this projection, all spins and labels. The space is diagonalized in full (`pspace_size` not smaller than
  its dimension). A symmetry label can only increase $g$. For CISD, $g\ge E_2(\mathrm{FCI})-E_1(\mathrm{CISD})$ by the
  separation theorem for a subspace. Without $g\ge0.01$ hartree (CISD: 0.1) there is no elementwise comparison and the
  tool fails.
- Unit $u=3\times10^{-7}$, from [`RDM-EQ-023`](../formulation/rdm/rdm.md#rdm-eq-023) at the least $g$: the MahoQC residual
  limit $1.46\times10^{-11}$ gives $4.2\times10^{-9}$; two independently converged orbital sets (gradients near
  $10^{-11}$, rotations near $2\times10^{-11}$, coupling to the Hamiltonian taken as 50 hartree) give a residual of
  $10^{-9}$ hartree and $2.8\times10^{-7}$. The second number is a budget, not a theorem.
- CISD: the external solver is iterative with an energy tolerance of $10^{-13}$ hartree. A vector error of
  $\sqrt{10^{-13}/0.1}$ gives $2\times10^{-6}$; the unit is $u=3\times10^{-6}$.
- An element of a spin block and a singular value or element of a transition matrix: $u$. An element of a spin-summed
  matrix of order $k$ is a sum over $2^{k}$ spin assignments: $2^{k}u$. A natural occupation: $2u$. A lowest eigenvalue of
  $\gamma$, $1-\gamma$: $u$; of P, Q or G: $2n_{\mathcal A}u$, because the pair and particle-hole operators of a unit
  vector have a squared norm of at most $2n_{\mathcal A}$.
- External traces: $N!/(N-k)!$ within the limit of the matrix times the number of diagonal elements.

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

<a id="calibration-plan-b"></a>
## Calibration of orders 1 and 2: plan

Fixed before any measurement (M8 part B, 2026-12-23), as the
[calibration rule](../design/rdm.md#thresholds) requires.

**Measured quantities.** The largest over all blocks of the matrices of one state:

| Check | Defect | Unit $u$ (starting scale) |
| --- | --- | --- |
| `rdm_trace` | Relative error of a nonzero trace of order 1 or 2 | $\tau_{\mathrm t}$ |
| `rdm_contraction` | Order 2 to 1, each removed spin and summed, absolute | $\tau_{\mathrm t}\max(1,N)$ |
| `rdm_spin` | Each form of the spin against M7, absolute | $\tau_{\mathrm t}\max(1,N^2)$ |
| `rdm_energy` | Against M7, divided by the absolute sum $A$ of the design | $\tau_{\mathrm t}$ |
| `rdm_eigenvalue` | $\max(0,-\lambda_{\min})/\max(1,\lVert M\rVert)$ for $1-\gamma$, Q and G separately | $32e(d+\sqrt D\,n)$ |

$\gamma$ and P are Gram matrices. They calibrate nothing and take the rule of the
other conditions. $\lVert M\rVert$ is the Frobenius norm divided by $\sqrt d$, a lower
bound of the spectral norm that needs no second eigenvalue problem.

**Regimes.** With $s=\sqrt D\,n$: `R1` $s\le200$, `R2` $s\le600$, `R3` $s\le2600$, `R4`
$s\le12000$. Larger $s$ is not measured and hence not decisive. For
`rdm_eigenvalue` the block dimension must also not exceed the largest one measured
for the type.

**Vectors.** For any normalized vector the checks hold, so no solve is needed. Each
case uses two reproducible vectors, normalized in the type under test: `flat`, all
coefficients uniform in $[-1,1]$, and `decaying`, the same times $8^{-L}$ with $L$ the
number of electrons outside the lowest orbitals, with one on the first determinant of
least $L$. The Hamiltonian has reproducible random integrals with the symmetry of
the case; the reference values are those of the M7 routines for this vector.

**Cases.** Full CI with $(n,N_\alpha,N_\beta)$ = (4,2,2), (5,3,2), (7,5,5) in `R1`,
(8,4,4) in `R2`, (10,5,5) in `R3`, (12,6,6) in `R4`; (6,3,3) and (8,4,4) with four labels;
CIS and CISD with two and three closed orbitals of 7 and CISD with four closed of 24
orbitals; ROHF CISD of 7 orbitals with one open one. Types binary32, binary64, binary128
and MPFR(256). The clean defects of every type come from its own run.

**Faults**, from the [mutation plan](#mutations), and the checks for which each is
relevant. They are made by a separate determinant-wise builder of the test,
which must equal the library without a fault:

| Fault | Trace | Contraction | Spin | Energy | Eigenvalue |
| --- | --- | --- | --- | --- | --- |
| 1: parity count of alpha, of beta | | yes | yes | yes | yes |
| 2: $N_\sigma$ or $N$ as factor | | yes | | | |
| 3: lower indices exchanged; one half omitted | | | | yes | |
| 4: intermediate strings limited to two closed holes (CISD) | yes | yes | yes | yes | |
| 5: block offset shifted by one | yes | yes | yes | yes | yes |
| 6: second half of the rows, second half of the columns, one label omitted | yes | yes | yes | yes | |
| 7: sign of the one-particle terms of Q and G | | | | | yes |

Fault 5 as a transposed triangle changes nothing for real matrices, and fault 8 does
not give a number but a missing string; both are left to the exact tests.
The defect of a fault does not depend on the precision, so it is measured in binary64. A fault
whose defect is below $10^{-9}$ for one state is not visible to that check there; it is
listed as unseen and does not count.

**Decision.** For check, type and regime let $c$ be the largest clean defect and $f$ the
smallest visible defect of a relevant fault, over the cases of the regime. The headroom is 8
and the margin is 4. The check is decisive if $8c<f/4$, and `not_decisive` otherwise.
The limit is the smaller of the unit $u$ and a constant per check, the cap, which is
a power of two not above $f/4$ of all decisive regimes of the check. If $u$ or the cap is below $8c$,
the regime is `not_decisive`; nothing is raised.

<a id="calibration-results-b"></a>
## Calibration of orders 1 and 2: results

Measured on 2026-12-23 with `calibrate_ci_density TYPE CASE`
([source](../../modules/ci/tests/calibrate_density.cpp)) in the Release build with
OpenBLAS and MPLAPACK. Cases, faults, headroom, margin and decision are those of the
[plan](#calibration-plan-b); none was changed afterwards. $c$ is the largest clean defect of
the regime, $f$ the smallest visible defect of a relevant fault, with its case and the number
of the fault. **n.d.** marks `not_decisive`.

The cases have $4\le n\le24$ active orbitals and $4\le N\le12$ active electrons in total. This is
the range sampled, not a condition for a limit: the regimes depend on $D\,n^2$ only, and the
eigenvalue also on the block dimension.

| Check | Regime | $c$ binary32 | $c$ binary64 | $c$ binary128 | $c$ MPFR(256) | $f$ | Case and fault of $f$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `rdm_trace` | `R1` | $1.3\cdot10^{-6}$ | $5.9\cdot10^{-16}$ | $3.9\cdot10^{-34}$ | $5.5\cdot10^{-77}$ | $5.5\cdot10^{-3}$ | `fci-6-labels`, 6, rows |
| `rdm_trace` | `R2` | $2.9\cdot10^{-5}$ | $2.2\cdot10^{-15}$ | $3.9\cdot10^{-34}$ | $3.5\cdot10^{-77}$ | $9.3\cdot10^{-3}$ | `fci-8-labels`, 6, columns |
| `rdm_trace` | `R3` | $2.3\cdot10^{-4}$ **n.d.** | $7.5\cdot10^{-14}$ | $1.8\cdot10^{-33}$ | $1.2\cdot10^{-76}$ | $3.7\cdot10^{-2}$ | `fci-10`, 6, columns |
| `rdm_trace` | `R4` | $1.1\cdot10^{-3}$ **n.d.** | $1.3\cdot10^{-12}$ | $5.1\cdot10^{-34}$ | $5.5\cdot10^{-77}$ | $4.0\cdot10^{-2}$ | `fci-12`, 6, rows |
| `rdm_contraction` | `R1` | $9.5\cdot10^{-7}$ | $1.8\cdot10^{-15}$ | $3.1\cdot10^{-33}$ | $2.8\cdot10^{-76}$ | $9.9\cdot10^{-3}$ | `fci-6-labels`, 6, rows |
| `rdm_contraction` | `R2` | $1.9\cdot10^{-6}$ | $3.6\cdot10^{-15}$ | $2.3\cdot10^{-33}$ | $2.8\cdot10^{-76}$ | $2.0\cdot10^{-2}$ | `fci-8`, 6, rows |
| `rdm_contraction` | `R3` | $5.2\cdot10^{-6}$ | $9.8\cdot10^{-15}$ | $6.2\cdot10^{-33}$ | $9.0\cdot10^{-76}$ | $1.8\cdot10^{-2}$ | `cisd-24`, 6, rows |
| `rdm_contraction` | `R4` | $1.3\cdot10^{-5}$ | $1.2\cdot10^{-14}$ | $1.4\cdot10^{-32}$ | $1.2\cdot10^{-75}$ | $9.3\cdot10^{-3}$ | `fci-12`, 1, beta |
| `rdm_spin` | `R1` | $1.7\cdot10^{-5}$ **n.d.** | $7.1\cdot10^{-15}$ | $5.8\cdot10^{-33}$ | $4.8\cdot10^{-76}$ | $3.0\cdot10^{-3}$ | `cis-7`, 1, alpha |
| `rdm_spin` | `R2` | $2.3\cdot10^{-4}$ **n.d.** | $1.6\cdot10^{-14}$ | $1.7\cdot10^{-33}$ | $4.7\cdot10^{-76}$ | $3.9\cdot10^{-3}$ | `fci-8`, 1, alpha |
| `rdm_spin` | `R3` | $3.4\cdot10^{-3}$ **n.d.** | $1.1\cdot10^{-12}$ | $1.8\cdot10^{-32}$ | $1.8\cdot10^{-75}$ | $2.0\cdot10^{-2}$ | `fci-10`, 1, alpha |
| `rdm_spin` | `R4` | $2.7\cdot10^{-2}$ **n.d.** | $3.0\cdot10^{-11}$ | $8.1\cdot10^{-32}$ | $4.2\cdot10^{-75}$ | $1.1\cdot10^{-4}$ | `fci-12`, 1, alpha |
| `rdm_energy` | `R1` | $6.1\cdot10^{-7}$ **n.d.** | $7.3\cdot10^{-16}$ | $1.2\cdot10^{-33}$ | $1.1\cdot10^{-76}$ | $7.3\cdot10^{-6}$ | `fci-7`, 1, beta |
| `rdm_energy` | `R2` | $3.4\cdot10^{-6}$ **n.d.** | $1.8\cdot10^{-15}$ | $7.0\cdot10^{-34}$ | $1.9\cdot10^{-76}$ | $1.8\cdot10^{-5}$ | `fci-8`, 1, alpha |
| `rdm_energy` | `R3` | $1.2\cdot10^{-5}$ **n.d.** | $9.4\cdot10^{-15}$ | $4.8\cdot10^{-33}$ | $9.3\cdot10^{-76}$ | $1.7\cdot10^{-5}$ | `cisd-24`, 1, alpha |
| `rdm_energy` | `R4` | $4.7\cdot10^{-5}$ **n.d.** | $3.5\cdot10^{-13}$ | $2.1\cdot10^{-32}$ | $2.8\cdot10^{-75}$ | $1.0\cdot10^{-5}$ | `fci-12`, 1, alpha |
| $1-\gamma$ | `R1` | 0 | 0 | 0 | 0 | $7.8\cdot10^{-3}$ | `fci-4`, 1, beta |
| $1-\gamma$ | `R2` | 0 | 0 | 0 | 0 | $2.4\cdot10^{-2}$ | `fci-8`, 1, beta |
| $1-\gamma$ | `R3` | 0 | 0 | 0 | 0 | $4.6\cdot10^{-2}$ | `fci-10`, 1, beta |
| $1-\gamma$ | `R4` | 0 **n.d.** | 0 | 0 | 0 | $1.6\cdot10^{-2}$ | `fci-12`, 1, beta |
| Q | `R1` | $5.2\cdot10^{-7}$ | $2.5\cdot10^{-16}$ | $9.2\cdot10^{-34}$ | $4.7\cdot10^{-77}$ | $6.9\cdot10^{-3}$ | `cis-7`, 1, alpha |
| Q | `R2` | 0 | 0 | 0 | 0 | $3.9\cdot10^{-2}$ | `fci-8-labels`, 5 |
| Q | `R3` | $1.8\cdot10^{-6}$ | 0 | 0 | 0 | $2.6\cdot10^{-1}$ | `cisd-24`, 1, alpha |
| Q | `R4` | $5.9\cdot10^{-4}$ **n.d.** | 0 | 0 | 0 | $3.3\cdot10^{-1}$ | `fci-12`, 1, beta |
| G | `R1` | $3.6\cdot10^{-7}$ | $7.7\cdot10^{-16}$ | $1.5\cdot10^{-33}$ | $1.5\cdot10^{-76}$ | $1.7\cdot10^{-2}$ | `fci-6-labels`, 1, beta |
| G | `R2` | $6.8\cdot10^{-7}$ | $2.1\cdot10^{-16}$ | $3.7\cdot10^{-34}$ | $9.2\cdot10^{-78}$ | $1.9\cdot10^{-3}$ | `fci-8-labels`, 1, alpha |
| G | `R3` | $4.2\cdot10^{-7}$ | $1.3\cdot10^{-15}$ | $1.5\cdot10^{-33}$ | $8.8\cdot10^{-77}$ | $8.4\cdot10^{-4}$ | `fci-10`, 1, beta |
| G | `R4` | $7.9\cdot10^{-8}$ **n.d.** | 0 | $5.0\cdot10^{-34}$ | $2.9\cdot10^{-77}$ | $1.5\cdot10^{-4}$ | `fci-12`, 1, beta |

The rule is in [`limits.hpp`](../../modules/rdm/include/mahoqc/rdm/limits.hpp). It takes the
type, the sizes and, for energy and eigenvalue, a scale; never a defect.

| Limit | Value | Cap | Decisive in binary32 | Other types |
| --- | --- | --- | --- | --- |
| `rdm_trace` | $\min(u,\mathrm{cap})$, relative | $2^{-10}$ | `R1`, `R2` | `R1` to `R4` |
| `rdm_contraction` | $\min(u,\mathrm{cap})$ | $2^{-9}$ | `R1` to `R4` | `R1` to `R4` |
| `rdm_spin` | $\min(u,\mathrm{cap})$ | $2^{-16}$ | none | `R1` to `R4` |
| `rdm_energy` | $\min(u,\mathrm{cap})\,A$ | $2^{-20}$ | none | `R1` to `R4` |
| `rdm_eigenvalue` | $\min(u,\mathrm{cap})\max(1,\lVert M\rVert)$, block dimension at most 1152 | $2^{-15}$ | `R1` to `R3` | `R1` to `R4` |

- No clean defect exceeds $0.027\,u$, so $u$ never decides against a check; the headroom of
  8 would need $c\le0.125\,u$. In binary64 and above the limit is always $u$.
- **Why binary32 fails.** For the energy $8c$ exceeds $f/4$ in every regime, for the spin from
  `R2` on. In `R1` the spin alone would separate ($8c=1.3\cdot10^{-4}$, $f/4=7.4\cdot10^{-4}$),
  but the plan fixes one cap per check, and `R4` lowers it to $2^{-16}$. The trace in `R3` is lost
  to the cap in the same way ($8c=1.8\cdot10^{-3}$, $f/4=9.2\cdot10^{-3}$, cap $2^{-10}$).
  The trace in `R4` separates only without the rounding to a power of two: $8c=0.00892$ and
  $f/4=0.01010$, but the largest power of two not above $f/4$ is $2^{-7}=0.00781$, so a cap of its
  own would not help. For the eigenvalue in `R4`, whose three matrices share one decision,
  $8c=4.7\cdot10^{-3}$ (Q) exceeds $f/4=3.7\cdot10^{-5}$ (G). A cap per regime would be
  a new rule and needs a new plan before new measurements. These numbers were recomputed after
  the review from the recorded output of the measurements; nothing was measured again.
- **Energy reference.** The reference is the quadratic form $x^{\mathsf T}Hx$ of the M7 routine
  for the same coefficients $x$, not divided by $x^{\mathsf T}x$; it is not the Ritz value of a
  solved state. The terms with integrals scale with $x^{\mathsf T}x$ on both sides, but the
  core energy has the factor $x^{\mathsf T}x$ in M7 and one in the energy from the matrices, so an
  error of the norm does not cancel completely. The table gives no measured bound for the
  difference from a Ritz value.
- **Cause of the largest binary32 trace and spin defects.** The vectors are normalized in the
  type under test by a plain sum over all coefficients. A scratch run whose norm is summed in
  binary64 lowers the trace defect of `fci-10` from $2.3\cdot10^{-4}$ to $2.9\cdot10^{-7}$
  and of `fci-12` from $1.1\cdot10^{-3}$ to $1.8\cdot10^{-6}$, and the spin defect of `fci-10`
  from $3.4\cdot10^{-3}$ to $2.9\cdot10^{-5}$. These defects are thus mostly the norm of the
  given vector, not the construction. The energy defect grows instead (`fci-10`: to
  $6.5\cdot10^{-5}$), so the energy stays without a decision. The table and the limits use the
  planned vectors.
- **MPFR.** Measured at 256 bits, the least precision MahoQC accepts. A scratch run with 512
  bits for `fci-7`, `cis-7` and `fci-8` gives the same ratios $c/u$ within a factor of a few and
  none above 0.004, as expected because both scale with $e$. The rule is therefore used for every
  MPFR precision.

**Unseen faults**, defect below $10^{-9}$, out of the 24 states (12 cases, two vectors):

| Fault | Check and unseen states | Seen by |
| --- | --- | --- |
| 1: parity | Contraction 2; $1-\gamma$ 17; Q 6 (alpha), 7 (beta) | Spin, energy, G in all states |
| 4: model rule | Every check 16: all full CI cases, where the rule does nothing | Same checks for CIS and CISD |
| 5: offset | $1-\gamma$ 10; Q 3 | Trace, contraction, spin, energy, G in all states |
| 6: one label omitted | Contraction 20; both orders lose the same label | Trace, spin, energy in all states |
| 7: sign in Q | Q **24** | No rounding check. The fault adds a positive matrix; the exact comparison `rdm-density` of part A finds it |

CTest `rdm-ci-calibration` repeats `R1` and `R2` in every enabled type and all faults, and fails if
a clean defect uses more than an eighth of its limit or a limit exceeds a quarter of a visible
relevant defect. `R3` and `R4` take up to 46 minutes per case and type and are run by hand; a change of the
kernel repeats them.

<a id="record-part-b"></a>
## Implementation record, part B

2026-12-23, implemented, reviewed and [corrected](#record-part-b-fixes). Construction of the matrices of orders 1 and 2 from CI
vectors, [`density.hpp`](../../modules/ci/include/mahoqc/ci/density.hpp). There is no new mathematics;
the source fidelity and mathematical correctness are those of part A.

**Implementation correctness.** The cases are the 25 of M7 (CIS, CISD, CASCI, full CI; RHF and
ROHF class sectors; label groups) and three more (three alpha electrons in three orbitals, a
filled space, one pair), each with every projection $\lvert\mathcal M_S\rvert\le\mathcal S$ that the
space allows: 66 spaces. They include no electrons, one electron at order 2, odd counts, an exhausted
spin and negative projections.

| Test | Content |
| --- | --- |
| `rdm-ci-oracle` | [`rdm-oracle.py --ci`](../../tools/reference/rdm-oracle.py) recomputes, by operators acting one at a time, every element of orders 1 and 2 of 132 integer states: a real one through the library and a complex one through the kernel in `std::complex<double>` with chunks of 3 rows and tiles of 2 columns. All 15241 nonzero elements are equal, and no other is nonzero |
| `rdm-ci-density`, `rdm-ci-density-mpfr` | In every enabled type: equality with a second, determinant-wise builder; equal elements for four other chunk and tile sizes; equality with the same state in the space without labels. In binary64: a space with more than one chunk of 1024 rows and more than one tile of 256 columns. Buffer counts, refused arguments and counts beyond `Index` |
| the same | End to end: up to two roots of the M7 solver per space with random integrals. Traces, partial traces, energy against the Ritz value, both spin forms against M7, and P, Q and G within the limits above. In binary32 the energy and both spin forms are evaluated and only the absence of a limit is checked; their values are not verified there. The comparisons use conservative scales, $\lvert E_{\mathrm{core}}\rvert$ for the energy and 1 for the eigenvalues, not the full scales of the calibration |
| `rdm-ci-calibration` | See the [results](#calibration-results-b) |

**Mutations**, each on a scratch copy; numbers are those of the [plan](#mutations):

| Mutation | Failing test |
| --- | --- |
| 1: parity of alpha; of beta | `rdm-ci-density`, `rdm-ci-oracle`, `rdm-ci-calibration` |
| 2: undiminished factor | `rdm-ci-density`, `rdm-ci-calibration`, `rdm-density` |
| 3: lower indices exchanged; one half omitted | `rdm-ci-density`, `rdm-ci-calibration`, `rdm-density` |
| 4: intermediate strings limited to the closed holes of the model; highest level of the space one too low | `rdm-ci-density`, `rdm-ci-oracle`, `rdm-ci-calibration` |
| 5: bra and ket of the packed triangle exchanged | `rdm-ci-oracle` (complex kernel) |
| 5: block offset shifted by one | `rdm-ci-density`, `rdm-ci-oracle`, `rdm-ci-calibration`, `rdm-density`, `rdm-packed` |
| 6: last row chunk; last tile | `rdm-ci-density`, `rdm-ci-oracle` |
| 6: last label omitted | `rdm-ci-density`, `rdm-ci-oracle`, `rdm-ci-calibration` |
| Rows of the wrong label group | `rdm-ci-density`, `rdm-ci-oracle` |
| 7: a one-particle sign in Q; in G | `rdm-density`; also `rdm-ci-density`, `rdm-ci-calibration` for G |
| 8: $K\cap A\ne\varnothing$ kept | `rdm-ci-density`, `rdm-ci-oracle`, `rdm-ci-calibration` |
| Conjugation of the kernel dropped | `rdm-ci-oracle` |
| Limits: cap of the eigenvalue $2^{-4}$; unit divided by 1024; spin or energy decisive in binary32 | `rdm-ci-density`, `rdm-ci-calibration` |
| Limits: cap of the trace or the contraction halved; contraction not decisive in `R4` of binary32 | `rdm-ci-density` |

**Runs before the review.** `ctest -R rdm` passed in the four build configurations of the project: 8 tests each
in the Debug build with sanitizers and the Clang build, 10 each in the Debug and Release
builds with binary128 and MPFR. In the last one `rdm-ci-density` took 4 s,
`rdm-ci-density-mpfr` 10 s, `rdm-ci-calibration` 21 s and `rdm-ci-oracle` 0.3 s.

<a id="record-part-b-fixes"></a>
### Corrections of part B after the review

Criteria, fixed on 2026-12-23 before the corrections were written. They are separate from the
[calibration plan](#calibration-plan-b), of which no case, input, limit or decision changes.

| Subject | Criterion | Test |
| --- | --- | --- |
| Arguments of `rounding_limit` | A scale that is infinite, NaN or negative and a spin population outside zero to the number of orbitals are errors of kind `internal_error`, also where no limit would be returned; no sum of populations is formed before that. Filled and exhausted spins, a scale of zero, the largest finite scale and very large unmeasured sizes stay valid | `rdm-ci-density`, `rdm-ci-density-mpfr`; the overflow case under the sanitizer |
| Bounds of the regimes | With ten orbitals, one determinant below, at and above each bound: no change at 200, and a change of the outcome directly above 600, 2600 and 12000 for a check that depends on it. Block dimension 1152 has a limit, 1153 has none. A scale below one counts as one for eigenvalues only | `rdm-ci-density` |
| Order of the random draws | The unchanged generator, compiled with the flags of the measured build, equals exactly one of the two orders in 853776 numerators, the number of coefficients of the largest case; the new source has that order in separate statements | `rdm-ci-density` against separately sequenced draws |
| Transport to the verifier | A component is written only if it is finite, at most eight times the number of determinants in magnitude, and an integer. Each determinant adds one product of two coefficients with components of magnitude at most two, hence at most $2\cdot2+2\cdot2=8$ | `rdm-ci-oracle` |
| Observations of the calibration | A defect, a divisor, a norm, a scale, an eigenvalue or a ratio that is not finite stops the program before any maximum. The arithmetic of finite observations is unchanged: equal output for small cases | `rdm-ci-calibration` |

**Order of the draws.** The unchanged generator, compiled by GCC with the flags of the Release
build, draws the magnitude before the sign: no difference in 853776 numerators, directly and
through the values of each type. The opposite order differs in 853290. The old and the new
source give the same 853776 numerators.

**Unchanged results.** Before and after the corrections, in the Release build, the output of
`calibrate_ci_density` is identical for `fci-4` and `cisd-7`, each with `faults` and in the four
types, and so are the 17526 lines of `test_ci_density --dump`. The calibration was not repeated for
`R3` and `R4`.

**Runs.** Only the tests of the changed files. All passed; the times are those of the last run of each:

| Build | Test | Time |
| --- | --- | --- |
| Debug with sanitizers | `rdm-ci-density` | 28.0 s |
| Release with binary128 and MPFR | `rdm-ci-density` | 4.4 s |
| the same | `rdm-ci-density-mpfr` | 11.5 s |
| the same | `rdm-ci-calibration` | 24.0 s |
| the same | `rdm-ci-oracle` | 0.3 s |

**Mutations**, one at a time on scratch copies compiled with the Release flags; the unchanged copy
passes `rdm-ci-density`, `rdm-ci-oracle` and `rdm-ci-calibration`:

| Mutation | Failing test and message |
| --- | --- |
| Finite check of the scale removed; sign check removed | `rdm-ci-density`: missing refusal: scale |
| Finite check only at orders 1 and 2 | `rdm-ci-density`: missing refusal: scale, order 3 |
| Check of the alpha population removed; of the beta population | `rdm-ci-density`: missing refusal: electrons |
| Bound 600 to 500; 2600 to 2500 | `rdm-ci-density`: decisive regimes |
| Bound 600 to 700; bounds exclusive | `rdm-ci-density`: binary32 trace at 600 |
| Bound 2600 to 4000 | `rdm-ci-density`: binary32 eigenvalue at 2600 |
| Bound 12000 to 11000; to 20000 | `rdm-ci-density`: largest regime; beyond the largest regime |
| Largest block dimension 1152 to 100000; exclusive | `rdm-ci-density`: largest dimension of a condition block |
| Scale of the eigenvalue not raised to one | `rdm-ci-density`: a scale below one |
| Random draws reversed | `rdm-ci-density`: order of the random draws |
| 0.25 away from zero added to nonzero real parts; to imaginary parts | `rdm-ci-oracle`: a dumped component is not an integer |
| Nonzero imaginary parts infinite | `rdm-ci-oracle`: a dumped component is not finite or out of range |
| NaN as contraction defect before finite ones | `rdm-ci-calibration`: a defect of contraction is not finite |
| NaN as lowest eigenvalue | `rdm-ci-calibration`: a lowest eigenvalue is not finite |
| Finite guard of the calibration removed | `rdm-ci-calibration`: an observation that is not finite is not refused |

As a control, the two NaN faults pass `rdm-ci-calibration` when the guards and their check are
removed, and the added 0.25 passes `rdm-ci-oracle` when the integer and range checks are removed:
the corrections are what finds them. With the sanitizer, a small program that calls `rounding_limit` reports a
signed overflow when the population checks are removed, and when the populations are added before
the return for an unmeasured size; it passes with the unchanged source. A changed bound of 200 has
no visible effect, since `R1` and `R2` have the same rules, and was not tried.

**Retries.** `tools/check-scalar-rules.py` first reported nine violations in `test_density.cpp`. They
were removed without a change of the checks made, and the three tests of that program, the dump
comparison and its mutations were repeated with the results above. The first run of the
mutations was stopped by a time limit of the shell and continued in a second one.

<a id="calibration-plan-c"></a>
## Calibration of orders 3 and 4: plan

Fixed before any measurement (M8 part C, 2026-12-23), as the
[calibration rule](../design/rdm.md#thresholds) requires. The limits of orders 1 and 2 and
their [results](#calibration-results-b) do not change; energy, spin and conditions use orders 1 and 2
only and have no limit at orders 3 and 4.

**Measured quantities.** For $k=3$ and $k=4$ separately, the largest over all blocks of the matrices of one state:

| Check | Defect | Unit $u$ (starting scale) |
| --- | --- | --- |
| `rdm_trace` | Relative error of a nonzero trace of order $k$ | $\tau_{\mathrm t}$ |
| `rdm_contraction` | Order $k$ to $k-1$, each removed spin and summed, absolute | $\tau_{\mathrm t}\max(1,N)$ |

**Regimes and vectors** are those of the [plan of part B](#calibration-plan-b): `R1` to `R4` by
$s=\sqrt D\,n$, and the vectors `flat` and `decaying` from the same generator, normalized in the type
under test.

**Cases and types.** The kernel costs about 30 ns (binary128) and 70 ns (MPFR) per multiply-add, so the
largest cases are measured in the hardware types only:

| Regime | Cases | binary32, binary64 | binary128, MPFR(256) |
| --- | --- | --- | --- |
| `R1` | Full CI (4,2,2), (5,3,2), (7,5,5), (6,3,3) with four labels; CIS of 7 orbitals with 2 closed; CISD of 7 with 3 closed, and with 2 closed and one open | orders 3, 4 | orders 3, 4 |
| `R2` | Full CI (8,4,4) without and with four labels; CISD of 9 with 4 closed | orders 3, 4 | orders 3, 4 |
| `R3` | Full CI (10,5,5) | orders 3, 4 | orders 3, 4 |
| `R3` | CISD of 14 with 4 closed | orders 3, 4 | order 3 |
| `R4` | Full CI (12,6,6) | orders 3, 4 | not measured |

The CISD case of 24 orbitals of part B is replaced, since its matrix of order 4 would need more than
20 GB. A combination of order, type and regime without a case is not measured and hence `not_decisive`.

**Faults**, made by the determinant-wise builder of the test and applied to both orders of a
contraction, except for the last one. They are measured in binary64 for every case:

| Fault | Trace | Contraction |
| --- | --- | --- |
| 1: parity count of alpha, of beta | | yes |
| 2: $N_\sigma$ or $N$ as factor | | yes |
| 4: intermediate strings limited to two closed holes (CIS and CISD) | yes | yes |
| 5: block offset shifted by one | yes | yes |
| 6: second half of the rows, second half of the columns, one label omitted | yes | yes |
| Zero contraction: elements whose upper and lower tuple share no spin orbital are dropped | | |

The last fault is new and is applied to order $k$ only. A partial trace and a trace of order $k$
contain only elements with a common index, so neither check can see it; it is measured to confirm
that, and is left to the elementwise comparison and $\langle\hat H'^2\rangle$. A defect below $10^{-9}$ is unseen, as in part B.

**Decision.** As in part B: headroom 8, margin 4, $c$ the largest clean defect and $f$ the smallest visible
defect of a relevant fault in the regime; `not_decisive` unless $8c<f/4$. The limit is the
smaller of $u$ and a cap. There is one cap **per check and order**, the largest power of two not above
$f/4$ of all decisive regimes; a regime where $u$ or the cap is below $8c$ is `not_decisive` for that
type. Orders 3 and 4 do not share a cap with each other or with orders 1 and 2, whose caps stay. A cap
per regime is not used, in accordance with the owner decision of 2026-12-23. Nothing is raised to
make a case pass.

<a id="calibration-results-c"></a>
## Calibration of orders 3 and 4: results

Measured on 2026-12-23 with `calibrate_ci_density TYPE CASE ORDER` ([source](../../modules/ci/tests/calibrate_density.cpp))
in the Release build with OpenBLAS and MPLAPACK, one process at a time, 3.8 hours in total. The rule (cases, faults,
headroom, margin and decision) is that of the [plan](#calibration-plan-c) and was not changed after the first
measurement. Its execution deviates in one point: the faults of full CI (12,6,6) at order 4 have no
result, see [below](#calibration-gaps-c). Symbols are those of the [results of part B](#calibration-results-b).

| Check | Order | Regime | $c$ binary32 | $c$ binary64 | $c$ binary128 | $c$ MPFR(256) | $f$ | Case and fault of $f$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `rdm_trace` | 3 | `R1` | $1.6\cdot10^{-6}$ | $1.0\cdot10^{-15}$ | $8.6\cdot10^{-34}$ | $8.8\cdot10^{-77}$ | $5.5\cdot10^{-3}$ | `fci-6-labels`, 6, rows |
| `rdm_trace` | 3 | `R2` | $2.9\cdot10^{-5}$ | $2.4\cdot10^{-15}$ | $1.0\cdot10^{-33}$ | $5.2\cdot10^{-77}$ | $9.3\cdot10^{-3}$ | `fci-8-labels`, 6, columns |
| `rdm_trace` | 3 | `R3` | $2.3\cdot10^{-4}$ **n.d.** | $7.6\cdot10^{-14}$ | $1.8\cdot10^{-33}$ | $8.3\cdot10^{-77}$ | $3.7\cdot10^{-2}$ | `fci-10`, 6, columns |
| `rdm_trace` | 3 | `R4` | $1.1\cdot10^{-3}$ **n.d.** | $1.3\cdot10^{-12}$ | not measured | not measured | $3.7\cdot10^{-2}$ | `fci-12`, 6, columns |
| `rdm_trace` | 4 | `R1` | $1.7\cdot10^{-6}$ | $5.9\cdot10^{-16}$ | $1.4\cdot10^{-33}$ | $1.3\cdot10^{-76}$ | $5.5\cdot10^{-3}$ | `fci-6-labels`, 6, rows |
| `rdm_trace` | 4 | `R2` | $2.9\cdot10^{-5}$ | $3.0\cdot10^{-15}$ | $2.7\cdot10^{-33}$ | $2.1\cdot10^{-76}$ | $9.3\cdot10^{-3}$ | `fci-8-labels`, 6, columns |
| `rdm_trace` | 4 | `R3` | $2.3\cdot10^{-4}$ **n.d.** | $7.7\cdot10^{-14}$ | $3.6\cdot10^{-33}$ | $1.9\cdot10^{-76}$ | $3.7\cdot10^{-2}$ | `fci-10`, 6, columns |
| `rdm_trace` | 4 | `R4` | $1.1\cdot10^{-3}$ **n.d.** | $1.3\cdot10^{-12}$ **n.d.** | not measured | not measured | not measured |  |
| `rdm_contraction` | 3 | `R1` | $1.4\cdot10^{-6}$ | $1.8\cdot10^{-15}$ | $1.5\cdot10^{-33}$ | $2.1\cdot10^{-76}$ | $1.1\cdot10^{-2}$ | `fci-6-labels`, 6, rows |
| `rdm_contraction` | 3 | `R2` | $1.9\cdot10^{-6}$ | $4.4\cdot10^{-15}$ | $2.3\cdot10^{-33}$ | $2.8\cdot10^{-76}$ | $1.9\cdot10^{-2}$ | `fci-8`, 6, rows |
| `rdm_contraction` | 3 | `R3` | $2.9\cdot10^{-6}$ | $7.1\cdot10^{-15}$ | $3.9\cdot10^{-33}$ | $9.0\cdot10^{-76}$ | $2.4\cdot10^{-2}$ | `fci-10`, 1, beta |
| `rdm_contraction` | 3 | `R4` | $1.1\cdot10^{-5}$ | $1.2\cdot10^{-14}$ | not measured | not measured | $9.4\cdot10^{-3}$ | `fci-12`, 1, beta |
| `rdm_contraction` | 4 | `R1` | $1.4\cdot10^{-6}$ | $2.7\cdot10^{-15}$ | $1.5\cdot10^{-33}$ | $1.4\cdot10^{-76}$ | $1.0\cdot10^{-2}$ | `fci-6-labels`, 6, rows |
| `rdm_contraction` | 4 | `R2` | $1.4\cdot10^{-6}$ | $2.7\cdot10^{-15}$ | $2.3\cdot10^{-33}$ | $2.1\cdot10^{-76}$ | $2.4\cdot10^{-2}$ | `fci-8-labels`, 6, rows |
| `rdm_contraction` | 4 | `R3` | $3.3\cdot10^{-6}$ | $8.9\cdot10^{-15}$ | $3.9\cdot10^{-33}$ | $6.2\cdot10^{-76}$ | $2.0\cdot10^{-2}$ | `fci-10`, 1, beta |
| `rdm_contraction` | 4 | `R4` | $1.1\cdot10^{-5}$ **n.d.** | $1.6\cdot10^{-14}$ **n.d.** | not measured | not measured | not measured |  |

| Limit | Order | Cap | Decisive in binary32 | binary64 | binary128, MPFR |
| --- | --- | --- | --- | --- | --- |
| `rdm_trace` | 3 | $2^{-10}$ | `R1`, `R2` | `R1` to `R4` | `R1` to `R3` |
| `rdm_trace` | 4 | $2^{-10}$ | `R1`, `R2` | `R1` to `R3` | `R1` to `R3` |
| `rdm_contraction` | 3 | $2^{-9}$ | `R1` to `R4` | `R1` to `R4` | `R1` to `R3` |
| `rdm_contraction` | 4 | $2^{-9}$ | `R1` to `R3` | `R1` to `R3` | `R1` to `R3` |

The limit is $\min(u,\mathrm{cap})$. The caps were found for each order separately and happen to equal
those of orders 1 and 2. No clean defect exceeds $0.027\,u$.

<a id="calibration-gaps-c"></a>
**Not measured.** One deviation from the plan:

- **Order 4 in `R4`, faults.** The plan had the run of full CI (12,6,6) in binary64. Order 3 took 75 minutes, and order 4 costs
  about four times as much, beyond the time set for the calibration. The run was
  stopped after a few seconds without a result, and no partial value was used. The clean defects of binary32 and
  binary64 in the table were measured, but without $f$ both checks are `not_decisive` at order 4 in `R4`, in every type.

Omitted by the plan itself:

- **Orders 3 and 4 in `R4`, binary128 and MPFR**, hence `not_decisive`.
- **CISD of 14 orbitals at order 4 in binary128 and MPFR.** `R3` rests there on full CI (10,5,5) alone.

**Truncated spaces.** CISD of 14 orbitals with 4 closed has $D=2221$ and $s\approx660$, just inside `R3`. The case of 24
orbitals that it replaces has $D=8841$ and $s\approx2257$. The largest $s$ measured in `R3` and `R4`, 2520 and 11088,
are those of full CI only. These are the sizes of the cases, not the bounds of the regimes.

**Binary32 trace.** `R3` fails the common cap at both orders: $8c=1.8\cdot10^{-3}$ is above $2^{-10}$. In `R4` a
separation was measured at order 3 only: $8c=0.0089192$ is below $f/4=0.009204$ of that regime, but the largest power of two
not above $f/4$ is $2^{-7}=0.0078125$. The rounding is not the only obstacle: the cap is common to
the regimes, and even without rounding it could not exceed $0.0054656/4=0.0013664$, from `R1`. At order 4 there is no
fault result in `R4`.

**Unseen faults**, in the completed runs. A dropped element without a common index of its tuples (zero contraction) is below
$10^{-9}$ in trace and contraction for every case, vector and order measured, as the plan expected. The parity (1) does not change
the trace. The contraction does
not see an omitted label where both orders lose it. At order 4 it does not see the limited closed holes in some CIS
and CISD states, and the trace does not see the omitted rows in some states of the smallest spaces.
These faults act on matrix elements, and the elementwise comparison sees them wherever they change an element of the
state; an omission that changes none is invisible to every check of that state. The factor faults (2) are different: they change
the factor of a partial trace and no matrix element. Only a check of the contraction can see them, not the
elementwise comparison and not the trace.

CTest `rdm-ci-calibration-high` repeats four cases, `fci-4`, `fci-5`, `cisd-7-open` and `fci-6-labels`, with both orders, all
faults and every enabled type. All four are in `R1`. The other cases of `R1` and all of `R2`, `R3` and `R4` are run by hand; a
change of the kernel or of the chunk and tile sizes repeats them.

<a id="record-part-c"></a>
## Implementation record, part C

2026-12-23, implemented, reviewed and [corrected](#record-part-c-fixes). Orders 3 and 4 from CI vectors, the memory charge of one
root and the calibration above. There is no new mathematics; the kernel and its constants are those of part B.

**Implementation correctness.** The three spaces added to those of part B are one orbital with two electrons (orders 3
and 4 exceed both $N$ and the number of spin orbitals), and CISD of two and of four electrons (the complete and an incomplete
space of the squared Hamiltonian). With every projection there are 69 spaces: all four models, RHF
and ROHF sectors, labels, exhausted spins and empty matrices.

| Test | Content |
| --- | --- |
| `rdm-ci-oracle` | [`rdm-oracle.py --ci`](../../tools/reference/rdm-oracle.py): every element of orders 1 to 4 of 138 integer states (69 spaces, real through the library, complex through the kernel with small chunks and tiles). All 142455 nonzero elements are equal and no other is nonzero |
| the same, squared Hamiltonian | 14 states, seven real and seven complex, with integer integrals. Python forms $2H'\Psi$ by operators one at a time; its exact squared norm equals four times the real part of [`RDM-EQ-013`](../formulation/rdm/rdm.md#rdm-eq-013) from the program, whose imaginary part is zero. Whether the norm inside the space equals the full norm agrees with the completeness expected for the space. The value of the norm inside is not compared with the program |
| `rdm-ci-density`, `rdm-ci-density-mpfr` | In every enabled type: exact equality of orders 1 to 4 with the determinant-wise builder, and exact partial traces 4→3→2→1 for each removed spin and the sum. Chunk and tile boundaries and labels on and off: orders 1 and 2 in every type, orders 3 and 4 in binary64 (these paths do not depend on the type) |
| the same | [`RDM-EQ-009`](../formulation/rdm/rdm.md#rdm-eq-009), orders 1 to 4, at $\mathcal M_S=0$ for even and odd states |
| the same | [`RDM-EQ-025`](../formulation/rdm/rdm.md#rdm-eq-025), exact, seven spaces: zero leakage for CASCI, full CI and CISD of two electrons; nonzero for CISD of four electrons and three other truncated spaces. The states are real. The numerical split into the parts inside and outside comes from the M7 products in the restricted space and in the space of every determinant. The identity of the energy and residual terms is checked in binary64 |
| the same | Solver states: traces and partial traces of orders 3 and 4 within the limits, first root of each space |
| `rdm-ci-density-memory` | See [below](#memory-record-c) |
| `rdm-ci-calibration-high` | See the [results](#calibration-results-c) |

The evidence independent of MahoQC code is that of the oracle: the full square, and whether there is
leakage. The size of the leakage is compared only in `rdm-ci-density`, with M7 products.

<a id="memory-record-c"></a>
**Memory charge.** `rdm-ci-density-memory` replaces the allocation functions of C++ and of GMP and compares the
largest number of bytes held with the charge, for maximum orders 1 to 4 and five kinds of space (one, with more than one chunk, at order 2 only).
The charge is the payload of the arrays; the temporary scalars of the functions are not in it. In the tested
spaces the retained matrices agree to the byte, and no construction, spin sum, partial trace or peak exceeds its
charge, in MPFR up to an allowance of 256 bytes for the temporary scalars. The closest peak in binary64
is 5035088 of 5035152 bytes. In MPFR only the spin sums exceed their charge, by 120 bytes.
The allowance is that of the tested spaces at 256 bits: the bytes of the temporary scalars grow with
the precision, and no other precision was tested. This is no bound of the heap for every space, precision or library.

A limit of exactly the charge is accepted. One byte less is refused before any density matrix is allocated;
planning and the message use memory, and the test requires less than 8192 bytes for a refusal. The elements are
bit-identical under the two limits compared, the charge itself and the largest `Index`. That no other sufficient
limit changes them follows from the code, which uses the limit only for the refusal. Arguments are
checked before the range of `Index`, and the range before the limit. MPFR covers two kinds of space only, one
of them up to order 3, for time.

This test found that a multiple-precision number allocates one word more than its limbs, observed with MPFR 4.2.2
and limbs of 64 bits: 40 bytes at 256 bits, not 32. MPFR does not promise this. `scalar_bytes` in the
library was corrected. Since 2026-12-24 `scalar_bytes` returns the size of `core`, which has its
[own test](mp2.md#stored-size).

<a id="tile-times"></a>
**Chunk and tile sizes.** One time comparison on a **shared host** under other load, Release build, one thread, seconds of one construction;
"both runs" are the first and last of each series and show the noise.

| Case | 1024/256, both runs | Tile 64 | 128 | 512 | 1024 | Rows 256 to 4096 |
| --- | --- | --- | --- | --- | --- | --- |
| binary64, full CI (10,5,5), order 3 | 0.29, 0.29 | 0.25 | 0.27 | 0.28 | 0.28 | 0.27 to 0.28 |
| binary64, full CI (10,5,5), order 4 | 1.26, 1.18 | 1.16 | 1.09 | 1.27 | 1.53 | 1.08 to 1.10 |
| binary64, full CI (14,2,7), order 3 | 2.30, 2.28 | 2.37 | 2.23 | 2.51 | 2.84 | 2.28 to 2.40 |
| binary64, full CI (12,6,6), order 2 | 1.43, 1.42 | 1.41 | 1.48 | 1.40 | 1.39 | 1.34 to 1.40 |
| binary32, full CI (10,5,5), order 4 | 0.69, 0.68 | 0.75 | 0.75 | 0.74 | 0.88 | 0.68 to 0.72 |
| binary128, full CI (8,4,4), order 4 | 5.64, 5.58 | 4.10 | – | – | 6.94 | – |
| MPFR(256), full CI (8,4,4), order 3 | 3.53, 4.26 | 3.54 | – | – | 4.18 | – |

No size is clearly better over the cases, so 1024 rows and 256 columns stay and are frozen. A tile of 64 was 27 %
faster in the one binary128 case, without a gain in the common types.

**Mutations**, each on a scratch copy and restricted to orders 3 and 4 where it touches the kernel; numbers are those of the [plan](#mutations):

| Mutation | Failing test |
| --- | --- |
| 1: parity of alpha; of beta | `rdm-ci-density`, `rdm-ci-oracle`, `rdm-ci-calibration-high` |
| 4: closed holes of the model; highest level one too low | the same three |
| 5: bra and ket of the packed triangle exchanged | `rdm-ci-oracle` (complex kernel) |
| 5: block offset shifted | the same three |
| 6: last row chunk; last tile | `rdm-ci-density`, `rdm-ci-oracle` |
| 6: last label | the same three |
| 8: $K\cap A\ne\varnothing$ kept | `rdm-ci-density`, `rdm-ci-oracle` |
| Element of zero contraction dropped at orders 3 and 4 | the same three; the calibration sees it at order 4 only through the changed matrix of order 3 |
| The same at order 4 only | `rdm-ci-density`, `rdm-ci-oracle`; **not** `rdm-ci-calibration-high` |
| 10: chunk, tile, index maps, strings, position tables, matrix of order 4, spin sums, partial trace, its tuple lists, significand or its extra word not charged; only the last step charged | `rdm-ci-density-memory` |
| 10: limit one byte early or late; limit before the range; refusal after the first matrix | `rdm-ci-density-memory` |
| Limits of orders 3 and 4: each cap doubled and halved; each number of decisive regimes one more and one less where possible; spin, energy or eigenvalue decisive | `rdm-ci-density` |

With the elementwise comparison removed from `rdm-ci-density`, the fault at order 4 is still found by the squared
Hamiltonian; with that removed too, the test passes. So traces and partial traces do not see it, and the elementwise
comparison is the primary check.

One mutation first survived: the temporary list omitted from the tuple lists of a partial trace. A direct
evaluation up to 399 orbitals shows that it changes the charge only for one orbital at order 4. That
value is now tested, and the mutation fails `rdm-ci-density-memory`.

**Runs.** `ctest -R rdm` passed in the four build configurations of the project: 10 tests each in the Debug build with
sanitizers and the Clang build, 12 each in the Debug and Release builds with binary128 and MPFR. A first run
had failed in two: a sign conversion that only Clang reports, and an allocation function that the memory
test had not replaced. `rdm-ci-density` was then shortened by omitting repetitions (orders 3 and 4 of the second root,
and boundaries and labels of orders 3 and 4 outside binary64).
After those runs the check of one orbital was added to `rdm-ci-density-memory`, and only that test was run again, in all four.
In the Release build with every type the longest test takes 44 s (`rdm-ci-calibration`, of part B); of the new ones,
`rdm-ci-density-memory` 35 s and `rdm-ci-calibration-high` 12 s. With sanitizers and every type, `rdm-ci-calibration` takes 397 s,
`rdm-ci-density-mpfr` 287 s and `rdm-ci-density` 183 s. The times are from the shared host.

**Not covered.** No external program was compared. In binary32 the energy and spin have no limit. The memory
of a whole run, its messages and exit status belong to part E.

<a id="record-part-c-fixes"></a>
### Corrections of part C after the review

2026-12-23. Only the memory test, this record and the
[memory clarification of the design](../design/rdm.md#memory-part-c) changed. The library, limits, plan, tables and
measured values of the calibration are the same, and nothing was calibrated again.

| Correction | Content |
| --- | --- |
| Range of a sum | `rdm-ci-density-memory` had only cases in which a product leaves the range of `Index`. Two cases are new in which every product fits and a sum does not: the label catalogue plus its positions, and the matrices plus the spin sums of orders 1 and 2 (28490 orbitals). They compute sizes only |
| Bit identity | The elements under the two limits were compared with `==`, which takes both signed zeros for equal. Now the bytes are compared in the binary types, and value, precision and sign in MPFR. A control in every enabled type requires that the two zeros differ |
| Allowance | The comment states that the number of temporary scalars is fixed, not their bytes, and that 256 bytes are for 256 bits. The value is unchanged |
| Records | The deviation from the plan, the truncated spaces, the binary32 trace, the cases of `rdm-ci-calibration-high`, the reach of the elementwise comparison, the content of the oracle for the squared Hamiltonian, and the scope of the [memory record](#memory-record-c) are stated more exactly above |

**Runs.** Only `rdm-ci-density-memory`, on a shared host under other load; it passed in all four builds:

| Build | Time |
| --- | --- |
| Release with binary128 and MPFR | 136 s |
| Clang | 1.7 s |
| Debug with sanitizers | 43 s |
| Debug with sanitizers, binary128 and MPFR | 92 s |

The first time is attributed to the load: later on the same host, copies compiled with the same flags took 19 s before the
corrections and 24 s and 18 s after them. All sizes printed by the test are the same before and after.

**Mutations** of scratch copies with the flags of the Release build with every type. The unchanged copy passes, also with
the two new cases exchanged. In the sum, the result is still formed by the checked addition and only its flag is ignored;
the checks of products stay.

| Mutation | Result of `rdm-ci-density-memory` |
| --- | --- |
| Overflow of a sum ignored | Fails: catalogue plus label positions beyond the range: not refused |
| The same, the two new cases exchanged | Fails: matrices plus spin sums beyond the range: not refused |
| `==` as comparison in the binary types | Fails: binary32: the comparison of bits misses the sign of zero |
| `==` as comparison in MPFR | Fails: mpfr: the comparison of bits misses the sign of zero |
| Zeros of the matrices negated under the largest `Index`, every type | Fails: binary32 cube 1: the limit changes the elements |
| The same in MPFR only | Fails: mpfr cube 1: the limit changes the elements |
| Zeros negated in every type, `==` as comparison and its control removed | Passes: the former comparison does not see it |

<a id="calibration-plan-d"></a>
## Calibration of transitions and three-index conditions: plan

Fixed before any measurement (M8 part D, 2026-12-23), as the
[calibration rule](../design/rdm.md#thresholds) requires. Only the time of the eigenvalue solver
for random matrices was measured before, to choose cases that can all be completed. The limits of
the checks calibrated in parts B and C do not change.

**Measured quantities.**

| Check | Defect | Unit $u$ (starting scale) |
| --- | --- | --- |
| `rdm_transition_trace` | Larger of the two spins of the difference of the trace and $N_\sigma\langle\Psi\vert\Phi\rangle$, absolute | $\tau_{\mathrm t}\max(1,N)$ |
| `rdm_eigenvalue` of T1, T2, T2' | $\max(0,-\lambda_{\min})/\max(1,\lVert M\rVert)$, for each of the three separately | $32e(d+\sqrt D\,n)$ |

The overlap is a plain sum over the common determinants in the type under test. For a pair $D$ is
the **larger** number of determinants. $\lVert M\rVert$ is the lower bound of
[part B](#calibration-plan-b). Regimes are those of part B by $s=\sqrt D\,n$.

**States.** `flat` and `decaying` are the vectors of part B. `orthogonal` is `flat` with its
coefficients in reversed order, made orthogonal to `flat` by one projection in the type under test and then
normalized. The conditions use `flat` and `decaying`. The pairs are (`flat`, `decaying`) and
(`flat`, `orthogonal`), whose target is zero, and for two models a pair of `flat` in each space.
Pairs across labels have structurally zero traces and calibrate nothing.

**Cases of the transition trace**, in all four types: the full CI, CIS and CISD cases of
[part B](#calibration-plan-b) with their regimes, and the pairs CIS with CISD over 7 orbitals
with 3 closed (`R1`) and over 9 orbitals with 4 closed (`R2`). The first version of this plan had pairs of CISD with full CI.
They cannot be formed, since the two models need different orbital classes; they were replaced
after a trial of the program with `fci-4` and `fci-5` and before any planned run. The results state the
[order of events](#timeline-d) more exactly.

**Cases of T1, T2 and T2'.** The time of an eigenvalue problem grows with $d^3$, so the types have
different cases. Labels are $p \bmod 4$ or, for `fci-12-eight`, $p \bmod 8$; $d$ is the largest dimension.

| Regime | Case | $D$ | $d$ | binary32, binary64, faults | binary128 | MPFR(256) |
| --- | --- | --- | --- | --- | --- | --- |
| `R1` | `fci-4`, (4,2,2) | 36 | 92 | yes | yes | yes |
| `R1` | `fci-5`, (5,3,2) | 100 | 180 | yes | yes | yes |
| `R1` | `fci-6-labels`, (6,3,3) | 104 | 80 | yes | yes | yes |
| `R1` | `cis-7-labels`, 2 closed | 5 | 125 | yes | yes | yes |
| `R1` | `cisd-7-labels`, 3 closed | 55 | 125 | yes | yes | yes |
| `R1` | `fci-7`, (7,5,5) | 441 | 497 | yes | yes | yes |
| `R2` | `fci-8-labels`, (8,4,4) | 1252 | 186 | yes | yes | yes |
| `R2` | `fci-8`, (8,4,4) | 4900 | 744 | yes | yes | no |
| `R2` | `cisd-14-labels`, 4 closed | 569 | 1008 | yes | no | no |
| `R3` | `fci-10-labels`, (10,5,5) | 15912 | 366 | yes | yes | yes |
| `R3` | `fci-10`, (10,5,5) | 63504 | 1460 | yes | no | no |
| `R4` | `fci-12-eight`, (12,6,6) | 107120 | 326 | yes | yes | yes |
| `R4` | `fci-12-labels`, (12,6,6) | 213744 | 633 | yes | no | no |

**Block dimensions.** The new check has its own bound: the largest dimension measured **for the type**, over
all regimes. A larger block is not decisive. If every run is completed this is 1460 in binary32 and
binary64, 744 in binary128 and 497 in MPFR. The bound of 1152 for $1-\gamma$, P, Q and G stays; the
two bounds do not extend each other.

**Faults**, measured in binary64 for every case and every pair of the type under test. The
determinant-wise builder of the test makes them; without a fault it must equal the library.

| Fault | Transition trace | T1 | T2 | T2' |
| --- | --- | --- | --- | --- |
| 1: parity count of alpha, of beta | cannot be seen | yes | yes | yes |
| 4: intermediate strings limited to two closed holes (CIS and CISD) | yes | | | |
| 5: block offset shifted by one | yes | yes | yes | yes |
| 6: second half of the rows, second half of the columns, one label omitted | yes | | | |
| 7: sign of the one-particle terms | | yes | yes | yes |
| 7: sign of the two-particle terms | | yes | yes | yes |
| 7: constant term of T1 omitted | | yes | | |
| 7: border of T2' doubled | | | | yes |
| 7: border of T2' halved, dropped, or with the other sign | | | | cannot be seen |
| 9: the bra taken for both states | yes | | | |
| 9: bra and ket exchanged | cannot be seen | | | |
| Spin blocks exchanged | yes, if $N_\alpha\ne N_\beta$ | | | |

"Cannot be seen" is a statement to be confirmed by the measurement; such a fault does not count. A
diagonal element has the parity twice, and an exchange of states transposes a real matrix. The other sign of the border is a unitary
transformation. The halved and the dropped border are averages of T2' with that
transform, hence still positive. Elementwise comparison with the verifier detects all of
these. A defect below $10^{-9}$ is unseen, as before.

**Decision.** As in parts B and C: visibility $10^{-9}$, headroom 8, margin 4; `not_decisive` unless
$8c<f/4$. The limit is the smaller of $u$ and a cap, the largest power of two not above $f/4$ of all
decisive regimes. A regime where $u$ or the cap is below $8c$ is `not_decisive` for that type. The transition
trace has a cap of its own. T1, T2 and T2' share one decision and one cap, as $1-\gamma$, Q
and G do, but share no cap with those. A type is decisive in a regime only if it was measured
there. No limit is raised to make a case pass. A planned run that is stopped is a deviation.

<a id="calibration-results-d"></a>
## Calibration of transitions and three-index conditions: results

Measured on 2026-12-23 and 24 with `calibrate_ci_states TYPE CASE` ([source](../../modules/ci/tests/calibrate_states.cpp))
in the Release build with OpenBLAS and MPLAPACK, one process at a time, 2.0 hours in total. Every run of the
[plan](#calibration-plan-d) was completed; there is no deviation. $c$ is the largest clean defect, $f$ the smallest visible defect of a
relevant fault, as in the [results of part B](#calibration-results-b); **n.d.** is not decisive.

| Check | Regime | $c$ binary32 | $c$ binary64 | $c$ binary128 | $c$ MPFR(256) | $f$ | Case, state and fault of $f$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| transition trace | `R1` | $6.0\cdot10^{-7}$ **n.d.** | $7.8\cdot10^{-16}$ | $1.3\cdot10^{-33}$ | $5.2\cdot10^{-77}$ | $3.5\cdot10^{-3}$ | `pair-fci-4`, orthogonal, rows |
| transition trace | `R2` | $1.7\cdot10^{-6}$ **n.d.** | $1.1\cdot10^{-15}$ | $1.1\cdot10^{-33}$ | $2.2\cdot10^{-77}$ | $2.1\cdot10^{-5}$ | `pair-fci-8`, orthogonal, columns |
| transition trace | `R3` | $3.8\cdot10^{-5}$ **n.d.** | $9.8\cdot10^{-15}$ | $1.3\cdot10^{-33}$ | $3.3\cdot10^{-76}$ | $4.6\cdot10^{-6}$ | `pair-fci-10`, orthogonal, columns |
| transition trace | `R4` | $7.0\cdot10^{-4}$ **n.d.** | $8.8\cdot10^{-14}$ | $3.2\cdot10^{-32}$ | $8.2\cdot10^{-76}$ | $1.7\cdot10^{-6}$ | `pair-fci-12`, orthogonal, columns |
| T1 | `R1` | $9.5\cdot10^{-7}$ | $3.8\cdot10^{-16}$ | $7.4\cdot10^{-34}$ | $7.6\cdot10^{-77}$ | $2.6\cdot10^{-3}$ | `fci-7`, flat, parity-alpha |
| T1 | `R2` | 0 | 0 | 0 | 0 | $2.5\cdot10^{-1}$ | `fci-8-labels`, decaying, parity-alpha |
| T1 | `R3` | 0 | 0 | 0 | 0 | $2.5\cdot10^{-1}$ | `fci-10-labels`, decaying, parity-alpha |
| T1 | `R4` | 0 | 0 | 0 | 0 | $7.1\cdot10^{-2}$ | `fci-12-eight`, decaying, parity-beta |
| T2 | `R1` | $9.7\cdot10^{-7}$ | $2.0\cdot10^{-15}$ | $1.9\cdot10^{-33}$ | $1.3\cdot10^{-76}$ | $2.5\cdot10^{-2}$ | `cis-7-labels`, decaying, parity-alpha |
| T2 | `R2` | 0 | 0 | 0 | 0 | $3.8\cdot10^{-3}$ | `cisd-14-labels`, flat, parity-beta |
| T2 | `R3` | 0 | 0 | 0 | 0 | $4.0\cdot10^{-1}$ | `fci-10-labels`, decaying, parity-alpha |
| T2 | `R4` | 0 | 0 | 0 | 0 | $1.2\cdot10^{-1}$ | `fci-12-eight`, decaying, parity-beta |
| T2' | `R1` | $1.3\cdot10^{-6}$ | $1.9\cdot10^{-15}$ | $2.5\cdot10^{-33}$ | $3.1\cdot10^{-76}$ | $2.8\cdot10^{-2}$ | `fci-5`, decaying, parity-beta |
| T2' | `R2` | $2.5\cdot10^{-6}$ | $2.0\cdot10^{-15}$ | $4.1\cdot10^{-33}$ | $1.1\cdot10^{-76}$ | $2.1\cdot10^{-3}$ | `fci-8-labels`, flat, parity-alpha |
| T2' | `R3` | $2.3\cdot10^{-6}$ | $2.5\cdot10^{-15}$ | $1.5\cdot10^{-33}$ | $1.1\cdot10^{-76}$ | $4.1\cdot10^{-4}$ | `fci-10-labels`, flat, parity-alpha |
| T2' | `R4` | $1.9\cdot10^{-6}$ | $2.5\cdot10^{-15}$ | $2.3\cdot10^{-33}$ | $2.2\cdot10^{-76}$ | $1.5\cdot10^{-4}$ | `fci-12-eight`, flat, parity-beta |

| Limit | Cap | Decisive in binary32 | binary64, binary128, MPFR | Largest block, binary32 and binary64 | binary128 | MPFR |
| --- | --- | --- | --- | --- | --- | --- |
| `rdm_transition_trace` | $2^{-22}$ | none | `R1` to `R4` | | | |
| `rdm_eigenvalue` of T1, T2, T2' | $2^{-15}$ | `R1` to `R4` | `R1` to `R4` | 1460 | 744 | 497 |

The limit is $\min(u,\mathrm{cap})$. No clean defect exceeds $0.0052\,u$. With this all rules of the rounding checks are final.

<a id="timeline-d"></a>
**Order of events.** The rule (visibility, headroom, margin, faults and decision) was written before any measurement. A trial of the program
then used the case `fci-4`, the pair `pair-cisd-7-fci`, which cannot be formed, and the pair `pair-fci-5`; the "`fci-5`" of the plan
means this pair, not the condition case. Only the pairs of CISD with full CI were then replaced, by those of CIS with
CISD, and the planned series started after that.

**Builders of the faults.** Without a fault, the determinant-wise builders were compared with the library element by element, with an
absolute allowance of 1000 $e$ of binary64, about $2.22\cdot10^{-13}$. The two add the same products in different orders, so
their elements are not bitwise equal. The states are normalized, and the allowance is far below the visibility of $10^{-9}$. This is a
cross-check up to rounding, neither exact equality nor a proven bound. The exact comparison is that of integer states
with the [verifier](#record-part-d).

**Transition trace.** The smallest visible faults are those of the orthogonal pairs, whose target is zero: the omitted
columns change the trace by $1.7\cdot10^{-6}$ only. This sets the cap. In binary32 the regimes `R2`, `R3` and `R4` are not
separated. `R1` alone would be ($8c=4.8\cdot10^{-6}$ is below $f/4$), but $8c$ is above the common cap, so
binary32 never decides this check. In the other types the cap is above $u$ for every space with a realistic number of
electrons.

**Conditions.** In binary32 $8c$ is at most $2.0\cdot10^{-5}$, below the cap of $3.1\cdot10^{-5}$. The cap has the value found for
$1-\gamma$, Q and G, from other measurements. A $c$ of zero, as for T1 and T2 in `R2` to `R4`, means that no computed lowest
eigenvalue was negative; the defect is one-sided, so it does not say that the eigenvalues are exact. T2' has positive defects in every regime,
and the three conditions share one decision. The dimension bounds rest on the regimes together: the largest block of each
type was measured in one regime only.

**Unseen faults.** What the plan expected was confirmed: the trace does not see the parity or the exchange of the states, and
the eigenvalues do not see a border that is halved, dropped or of the other sign; no such defect is above $6.7\cdot10^{-14}$. In addition:

- T1 does not see the sign of the one-particle terms in any of the 26 states. T2, T2' and the elementwise comparison do.
- T1 and T2 miss a parity in several `flat` states and an offset of the blocks in some states with labels.
- The trace misses the omitted label in the orthogonal pairs of the cases without labels, where it removes everything and the target
  is zero; the limited closed holes in both pairs of CIS with CISD and in CIS; and the offset or the exchanged spins in some orthogonal pairs.

The elementwise comparison with the [verifier](#record-part-d) sees each of these where it changes an element.

CTest `rdm-ci-calibration-states` repeats the eleven pairs of `R1` and `R2` in every enabled type, `fci-4`, `fci-6-labels` and
`cisd-7-labels` in binary32 and binary64, the first two in binary128 and the first in MPFR, all with their faults. The others are run by hand; a change of the kernel or of the chunk and tile sizes repeats them.

<a id="record-part-d"></a>
## Implementation record, part D

2026-12-23, implemented, reviewed and [corrected](#record-part-d-fixes). Transition matrices, the remaining sizes of the memory plan, natural
orbitals, conditions and invariances of CI states, and the last calibration. There is no new mathematics.

**Kernel.** The construction of orders 1 to 4 and that of a transition matrix share the strings, the index maps and the filling of
one column. Their loops over products are separate, and that of orders 1 to 4 was not reordered. The elements
before and after the change were written out in binary32, binary64, complex binary64, binary128 and MPFR(256) for all 69 spaces
of part C, orders 1 to 4, with the default chunk and tile and four small ones, and for two larger spaces at orders 1 and 2
(one of them not in MPFR). All 504 matrices of each type (502 in MPFR) with 1987287 elements (1910733) agree **bit for bit**. The two runs
of a comparison need the same number of BLAS threads: binary32 and binary64 differ in the last bits between one
and several threads, and did so before the change.

| Test | Content |
| --- | --- |
| `rdm-ci-states-oracle` | [`rdm-oracle.py --states`](../../tools/reference/rdm-oracle.py) applies the operators one at a time in exact integers. All 502 transition matrices with 7063 nonzero elements are equal, bra conjugated, real through the library and complex through the kernel. So are P, Q, G, T1, T2 and T2' of 24 states (12 spaces, real and complex), with 2340 nonzero border elements |
| the same, spectra | 3038 lowest eigenvalues against `mpmath` with 90 digits, allowance $16e\sqrt d\,\lVert M\rVert_F$. This is a choice for a backward stable solver, not a proven bound. Complex blocks of more than 40 rows are compared elementwise only |
| `rdm-ci-states`, `rdm-ci-states-mpfr` | In every enabled type, integer states exactly: elements against the determinant-wise builder, traces against $N_\sigma$ times the overlap, exchange of the states, selection rule; pairs of one space, two labels, two models and two total spins |
| the same | Chunk and tile boundaries with one row and one column, and with more than 1024 rows and 256 columns; refusal of spaces with other orbitals, labels, catalogue, classes or electrons |
| the same | Roots of the M7 solver with unequal root counts per label and two total spins: trace, exchange, singlet–triplet spin sum; natural orbitals per label, decreasing, with sum $N$. For integer states of opposite parity the spin sum is exactly zero |
| the same | The [analytic cases](#analytic-cases) that need a CI vector: occupations of a pair, CIS of one excitation, conjugation of $c=(1,\mathrm i)$ |
| the same | [`RDM-EQ-012`](../formulation/rdm/rdm.md#rdm-eq-012) against the angular values of M7; rotation of a full space; see the [table](#invariances-status) |
| the same | The [limits](#calibration-results-d) at, below and above every bound |
| `rdm-ci-states-memory` | See [below](#memory-record-d) |
| `rdm-ci-calibration-states` | See the [results](#calibration-results-d) |

The evidence independent of MahoQC code is that of the oracle. The condition matrices of the other types are compared
with those of binary64, which the oracle checks.

<a id="memory-record-d"></a>
**Memory.** `rdm-ci-states-memory` counts the bytes held, as in [part C](#memory-record-c). The pair peak, the natural
orbitals, the natural and the condition step and the state peak never exceed their charge in binary32, binary64 and binary128. The retained columns agree
to the byte. The charge of the natural step is above the need by up to the coefficients of the largest label, because the state peak adds
the orbitals of all labels; its matrix is therefore tested by value, not by the bytes held. The pairs cover six shapes, two of them beyond one chunk or one tile; the states four small shapes, three in MPFR. In MPFR there are
two allowances for temporary scalars, 256 bytes for the kernels and 2048 for the eigensolver of MPLAPACK (at most 1488
measured above the charge of a step). They hold for the tested spaces at 256 bits only. A charge equal to the limit is accepted and
one byte less refused. Tested sizes beyond `Index` include those where only a sum does not fit: matrices plus step, two labels of
columns, T2' plus its copy.

<a id="mutations-d"></a>
### Mutations and runs, part D

82 mutations of scratch copies, in the flags of the Release build with every type; the named test failed for 79.

| Mutations | Number | Failing test |
| --- | --- | --- |
| Item 7: signs, constants and places of Q, G, T1 and T2; border of T2' of the other sign, halved, dropped, or its corner of the other sign | 21 | `rdm-ci-states-oracle` |
| No conjugation of the bra, in the product shared with orders 1 to 4 | 1 | `rdm-ci-states` and `rdm-ci-states-oracle` |
| Item 9: row and column exchanged, the space or label of one state used for both | 5 of 6 | `rdm-ci-states` |
| Item 12: no conjugation of natural orbitals, increasing occupations; T2 solved from the whole T2' | 3 | `rdm-ci-states` |
| Item 10: terms of the pair and state peaks, of the retained columns and of the eigenvalue step; limit one byte off in either direction | 17 of 18 | `rdm-ci-states-memory` |
| Scale of a pair from the bra, the ket, the smaller space or the sum | 4 | `rdm-ci-states` |
| New limits: cap, regimes, order, dimension bounds, unit and scale | 28 of 29 | `rdm-ci-states`, for the bound of MPFR `rdm-ci-states-mpfr`, for the bounds of the regimes `rdm-ci-density` |

The three that pass change no result that can be reached:

- The rows of the ket tested with the level rule of the bra: this rule only skips rows that are zero.
- `entry + count_a * count_b` without checks in the product of two lists of counts. The planner cannot reach an overflow there. It
  charges P first. Let $M$ be the largest count of mixed-spin pairs of one label. The pairs of equal orbitals all have the
  code zero, so $M\ge n$, and no count of same-spin pairs is above $M$. A product with three orbitals has nonnegative terms and
  at most $nM\le M^2$ rows per label, and the matrix of P with $M^2$ elements has already fitted in bytes. The checks stay in the code; for a
  direct call of the internal counter this argument does not hold.
- The bound of `R1` at 199 instead of 200: no rule treats `R1` and `R2` differently.

The charge of the matrix in the natural step also passed at first, because the peak hides it. The step is now tested by value.

**Runs.** The tests of `rdm`, of `ci/density.hpp` and of `symmetric_eigen` passed in the four configurations: 16 with Clang and in Debug
with sanitizers, 19 in the Release and Debug builds with every type. The first run failed in two places. `linalg-symmetric_eigen` expected the
wrong error kind for an order beyond the range (the [rule](../design/linear-algebra.md) is `internal_error`), and Clang refused a lambda in
`test_states.cpp`. After the corrections the tests of this part and of `symmetric_eigen` were run again, all 16 with Clang.

| Test | Release, every type | Debug with sanitizers, every type |
| --- | --- | --- |
| `rdm-ci-states` | 7 s | 82 s |
| `rdm-ci-states-mpfr` | 16 s | 142 s |
| `rdm-ci-states-memory` | 11 s | 54 s |
| `rdm-ci-states-oracle` | 29 s | 53 s |
| `rdm-ci-calibration-states` | 9 s | 32 s |

**Existing programs.** `symmetric_eigen`, which they use, now shares its workspace query with a new function. The ten programs were built
with Clang from the previous commit and from this tree and run on the 132 inputs of the regressions and samples, in binary64
where another type was given except binary32 (one run each). Standard output and side-cars are equal to the byte, apart from the
revision, start and wall time and the path of the basis data. In one run both refuse in the same way because its output directory did not exist. No
reference value was compared.

**Not covered.** No external program was compared. The plan and the phases of a whole run belong to part E.

<a id="record-part-d-fixes"></a>
### Corrections of part D after the review

2026-12-24. The runs and mutations above are those before the review. The kernel, the limits, the plan, the tables and the measured values of
the calibration are the same, and nothing was calibrated again. No charge that can be represented changed.

| Correction | Content |
| --- | --- |
| Range of the workspace query | [`symmetric_eigen_workspace`](../design/linear-algebra.md#symmetric-eigen-workspace) checks the square of the order before the back end. For an order far beyond any matrix the judge had observed a wrapped size of 16 with status zero, although $3n$ fits. `linalg-symmetric_eigen` tests the first order whose square does not fit, 3037000500. The eigensolver is unchanged |
| Order of the checks in the plan | The bytes of a matrix are computed before the query. `rdm-ci-states-memory` plans 1280 orbitals of one label: the matrix of T1 (dimension 1047756800) fits, the square of the dimension of T2' (3144910080) does not, and the error is `unsupported` |
| Partial trace in the state peak | Eight orbitals of one label without electrons at order 4: the partial trace is the largest step, and the peak is compared by value. Eight instead of the six orbitals where this first happens leave room for another LAPACK workspace. Only sizes are computed |
| Natural orbitals | For 30 and 10 orbitals the retained bytes and the step are compared by value, with the lists that grow and the one scalar of the query |
| Step of a pair | One electron in 40 orbitals: the step equals that of one state plus a second chunk and a second list of columns. The growth of the charge from binary32 to the wider types shows that the scalars decide it, not the building of the strings |
| State peak | Before, each inner measurement reset the peak, so the reported value was that of the last interval only. Now it covers the construction with the spin sums, the natural orbitals and every condition, above one starting point, with what is retained. Names and messages are made outside the measurement. Partial traces and staging are not run in this test and not measured |
| Records | The limits of the MPFR allowances [below](#mpfr-excess-d), the meaning of a zero $c$, two upper bounds, the comparison of the builders, the order of events and the reason of one surviving mutation are stated more exactly above |

<a id="mpfr-excess-d"></a>
**Excess in MPFR.** Measured by the independent reviewer and checked by the judge, not repeated for the corrections. Peak bytes of
`symmetric_eigen` alone above its workspace and the scalar of the query, with matrix and eigenvalues already allocated:

| Order | 256 bits | 512 bits | 1024 bits |
| --- | --- | --- | --- |
| 2 | 2088 | 3784 | 7176 |
| 3, 5, 10, 20, 40 and 80, each | 2288 | 4144 | 7856 |

This agrees with a linear growth with the precision and shows no growth over the sampled orders. It is no bound for other orders or
builds. The net excess of a whole step is smaller, because its charge has slack. With four orbitals, one alpha and four beta electrons and two
alternating labels, the condition step was 688, 2544 and 6256 bytes above its charge at the three precisions, and the pair 272 bytes at 1024 bits.
The allowances of `rdm-ci-states-memory`, 256 and 2048 bytes, are for its shapes at 256 bits only. Its largest net excess, measured again
with the corrected test, is 1488 bytes, in the condition step of four orbitals. In the binary types no phase and no peak is above its charge.

**Runs**, on a shared host under other load. Only the two changed tests; all passed at the first attempt:

| Build | `rdm-ci-states-memory` | `linalg-symmetric_eigen`, both variants |
| --- | --- | --- |
| Release with binary128 and MPFR | 12.3 s | below 0.1 s |
| Clang | 0.4 s | below 0.1 s |
| Debug with sanitizers | 24.0 s | 0.3 s or less |
| Debug with sanitizers, binary128 and MPFR | 81.3 s | 0.4 s or less |

The other tests of `rdm` and of the eigensolver were not run again with the corrections.

**Mutations** of scratch copies with the flags of the Release build with every type; the unchanged copies pass.

| Mutation | Result |
| --- | --- |
| Square of the order not checked | `linalg-symmetric_eigen` fails: 3037000500 is not refused |
| Workspace asked for before the bytes of the condition matrix | `rdm-ci-states-memory` fails: square of the dimension of T2', wrong kind of error |
| Partial trace not in the state peak | The same test fails: state peak with the partial trace |
| Scalar of the query not charged | Fails: charge of the natural step |
| List of the steps of a pair not charged | Fails: charge of the step of a pair |
| Orbital numbers charged once | Fails: charge of the natural orbitals |
| Peak of an earlier interval lost, in the test itself | Fails: the peak of an earlier interval is lost |
| The same without the check on fixed blocks | Fails: binary32 plain state 1: the peak misses an interval |
| Row list of a condition not charged | **Passes** |

The row list and the solver are not live together, so the charge takes the larger of the two. With the LAPACK libraries used here
the solver decides in the tested shapes: the omission leaves every printed charge and measured size the same. Another workspace could make the list
decide, so it stays in the charge. The order of the two statements for the natural orbitals is not tested: it would need more
than three billion orbitals of one label.

<a id="record-part-e"></a>
## Implementation record, part E

2026-12-24, as implemented; the review and what it changed are in the [corrections](#record-part-e-fixes). The input `ci.density` of [`mahoqc-ci`](../manual/mahoqc-ci.md#reduced-density-matrices), its
output, side-car files and memory plan, following the [design](../design/rdm.md). There is no new mathematics, and no
[limit](#calibration-results-d), kernel, chunk or tile changed.

| Test | Content |
| --- | --- |
| `rdm-executable-contract` | Defaults, unknown keys, type and range of every member; kind, location and order of the errors; refusal before the SCF and after the reference |
| `rdm-executable-files` | H3 with orders 1, 2, 3 and LiH with orders 1, 2, 4 in every enabled type. The [reader](../../apps/ci/tests/density_reader.py) uses the Python standard library and was written from the [format](../design/side-car-format.md), not from the writer. From the files, in exact rational arithmetic: traces, partial traces between adjacent orders that were written, spin sums and the energy with the files of the integrals. Of the occupations: their order, number, sum and sum of squares, not each eigenvalue. Two sufficient values of `memory_mib` give the same numbers and the same bytes |
| `rdm-executable-edges` | No electron of one spin; one orbital; one root (`transitions` is empty); `max_order` 1; CIS and CISD from ROHF; two labels with two roots and one root; replay of the echoed input with the same numbers and bytes |
| `rdm-executable-oracle` | See below |
| `rdm-executable-molecules` | LiH: the value of [`RDM-EQ-012`](../formulation/rdm/rdm.md#rdm-eq-012) from the files of a run, for $\Lambda^2$, against the value that M7 reports |
| `rdm-executable-failures` | See below |
| `ci-plan`, `rdm-ci-plan-mpfr` | The [memory plan](../design/rdm.md#memory-part-e) by value, equality and one byte less, in every enabled type, with MPFR at 256 and 300 bits |
| `io-sidecar` | Files written in pieces, moved, published, dropped; the bound of the buffer; `close()` |

**Verifier, end to end.** `rdm-executable-oracle` reads the integrals, labels, energies and residuals that the program wrote for H3 (three orbitals,
two alpha and one beta electron) in every enabled type. It uses neither CI coefficients nor spins of the output; a shift by the spin operator
separates the doublets. [`ci-oracle.py`](../../tools/reference/ci-oracle.py) and
[`rdm-oracle.py`](../../tools/reference/rdm-oracle.py) give the roots and matrices from the integrals. All elements of orders 1 to 4 (order 4 is zero with three electrons),
the lowest eigenvalue of every block of $\gamma$, $1-\gamma$, P, Q, G, T1, T2 and T2' (the first two since the [corrections](#record-part-e-fixes)), and trace, norm, overlap and elements of every transition matrix agree.
The allowance follows from an estimated error of the vector: residual and rounding of the matrix, divided by the gap. No difference of vectors is measured. The
factor 32 of the rounding is a chosen allowance, not a constant of a theorem. In binary32 a cap on the estimate refuses a comparison without
meaning; it is neither a limit of the energy nor the error allowed for an element. Both were changed while the test was written, the factor from 256
to 32 and the cap from $2^{-10}$ to $2^{-8}$, so they are not an independent calibration. Thus this test does not bound the rounding of the
matrices; the elementwise tests of parts B to D do. In H3 the spectra of T2 and T2' have the same lowest eigenvalue. One orbital
with a pair separates them: 1 and 0, tested in `rdm-executable-edges`.

**Failures.** `rdm-executable-failures` uses a separate test program that is not installed: `main.cpp` of `mahoqc-ci` with the
calls `write`, `close` and `rename` wrapped by the linker. The released program holds no such code. The first, a middle and the last density file and the first file after
them fail in turn, over a directory with files of an earlier run. A failed write or close leaves every earlier file as it was. A failed
rename leaves the files renamed before it, each complete, and the others as they were. No temporary file stays. A decisive check
that fails (trace, energy, spin, a nonfinite number, forced by altered solutions) gives `numerical_failure` and publishes nothing.

**What is not shown.** A decisive check judges rounding, not the convergence of a root. The structural zero is tested with an
altered matrix, because no solution of the solver can produce such an element. In binary32 the spin and energy checks are
never decisive; their values are reported and not verified. `mahoqc-ci` does not read an FCIDUMP, so there is no test
with that input.

**Correction of M7** (owner decision of 2026-12-23). The size of an MPFR number in `apps/ci/plan.hpp` lacked one word. It is now that of
the module `rdm`. The plan of the integral transformation in `posthf`, under the same `ci.memory_mib`, still left the word out at the time
of part E; it was corrected on 2026-12-24 ([record](mp2.md#stored-size)). An MPFR run
close to the limit that was accepted before can now be refused, also without `ci.density`; the [manual](../manual/mahoqc-ci.md#memory) says so. Binary types are unchanged.

**Without `ci.density`.** The program before and after part E ran the seven inputs of `samples/M000007/` in binary64 and three of them
(`ci-casci-water`, `ci-cis-water`, `ci-fcidump`) in MPFR(256). The JSON documents, the exit status and the bytes of the side-car files are
equal, apart from revision, times and the path of the data directory. The regression inputs were not compared; that is done once, at
the closure of the milestone.

<a id="mutations-e"></a>
### Mutations and runs, part E

51 mutations of scratch copies, with the flags of the Release build with every type; 50 fail a test, the unchanged copy passes.

| Mutations | Failing test |
| --- | --- |
| Limit not applied; equality refused; energy not checked; not decisive reported as passed, for a block and for a condition; nonfinite accepted; forbidden element not looked for | `rdm-executable-failures` |
| No warning | `rdm-executable-files` |
| Files published at once, per label, or before the pairs; wrong root in a file name | `rdm-executable-failures` |
| Elements reversed; spin blocks reversed; triangle by rows; wrong order in a file; spin sum missing | `rdm-executable-files` |
| Bra and ket exchanged; alpha and beta of a transition exchanged | `rdm-executable-oracle` |
| `cluster_size` across labels, or without the lower neighbours | `rdm-executable-failures` |
| T2 taken from T2' | `rdm-executable-edges` |
| Each term of the memory plan omitted (but one, below); each phase not compared; limit one byte early or late; word of an MPFR number omitted | `ci-plan`, `rdm-ci-plan-mpfr` |
| Location of a `write` element; order of the errors; no bound before the SCF; root count after the memory | `rdm-executable-contract` |

The **surviving** mutation omits the tuple labels of the structural zero from the state peak. In all shapes tried (4 to 40 orbitals, 1 to 8 labels) another step
is larger, so it changes no charge; the size itself is tested. Ten others survived at first: the terms were hidden by a
larger one, T2 and T2' agreed in H3, `max_order` was not tested against `write`, and no test held a forbidden element. Tests were added for each.

`ctest -R 'rdm|^ci-|^io-' -E nehalem`, one BLAS thread, on a shared host:

| Build | Tests | Time | Longest `rdm-executable-*` |
| --- | --- | --- | --- |
| Release, binary128 and MPFR | 54 | 110 s | 7.5 s |
| Clang | 49 | 37 s | 3.8 s |
| Debug with sanitizers | 49 | 316 s | 22 s |
| Debug with sanitizers, binary128 and MPFR | 54 | 1231 s | 34 s |

All passed. The Clang build had first failed on a sign conversion in a test. `io-sidecar` first took 208 s in the last build, because the
MPFR file of its new case was far longer than needed; it now takes 32 s. After the table was
measured, tests were added and types were written out for the rules of [scalar types](../design/scalar-types.md), which changes no value.
Then only the tests of `mahoqc-ci` (`rdm-executable-*`, `ci-executable-*`, `ci-plan`, `rdm-ci-plan-mpfr`) and, after its change, `io-sidecar`
ran again in all four builds, and passed. The comparison without `ci.density` was repeated with the last program; the mutations were run before
the types were written out.

<a id="record-part-e-fixes"></a>
### Corrections, part E

2026-12-24. The review found no wrong number, file or exit status, but tests that twelve faults of the report passed. The checks
below were written down before the tests. No limit, tolerance or program code changed.

| Check | Fixed before its implementation |
| --- | --- |
| $\gamma$ and $1-\gamma$ | In `rdm-executable-oracle`, for each spin and each label with an active orbital: the overlaps of the images of the independent state under annihilators, and separately under creators. Exactly these keys, each once, with the signed net numbers of the row operator; the lowest eigenvalue of each block, their minimum, one summary record |
| Arguments of the limits | In `rdm-executable-failures`: every call of `rounding_limit` and `transition_trace_limit` by the report is observed with its arguments and passed on unchanged. Kind, order, determinants, orbitals, populations, dimension and scale are compared with a list made from operators on the determinants of the test. The state has four alpha and three beta electrons, so that orders 3 and 4 have nonzero traces; the two labels have different numbers of determinants; one block of G has a scale above one |
| Limits in the output | The same test: each record and each entry of `thresholds` has the decimal of the real function at those arguments; an undecided check and a structural zero have no entry |
| Overlap and populations of a pair | Two normalized columns of one label with overlap 3/5 and unequal positive populations: overlap, both traces and both defects |
| A spin without electrons | Exact zero, `passed`, limit 0 and no entry in `thresholds`, also in binary32, where the other spin is `not_decisive` |
| Memory left for a solve | The allowance that reaches the solver of each label, in a run over several labels: with transitions it is smaller by the bytes of the columns of the labels before, counted by the test, otherwise equal |

**What was wrong.** The [record](#record-part-e) had claimed values of $\gamma$ and $1-\gamma$ that no test compared, except one block of helium. The limits
had been compared only between two places of the output. The statements about the memory of MPFR numbers, the source of the
allowance of the verifier, the files read and the errors were inaccurate; they are corrected in place, in the design and in the manual.

**What the tests do.** The arguments of the limits are observed by functions in the test program, which call the real ones; the
program and its limits are unchanged. Small arguments give the same limit for several orders, therefore the arguments themselves are compared.
The scales come from sums in another order and agree within 4096 epsilon times the larger of one and the scale, a chosen allowance; everything else is
compared exactly. The observed traces and contractions include orders 3 and 4. The memory of a solve is observed in the same way at its call in
`main.cpp`, for H3 with two labels in every enabled type. The condition blocks of the verifier are compared as a set: a missing, additional or
repeated block fails. An element of $\gamma$ or $1-\gamma$ is allowed the error of an element of the files, a block of dimension $d$ thus $d$
times that (Weyl).

**Mutations.** The twelve faults that had survived, each alone in a scratch copy of `apps/`, compiled as the test program with
optimization `-O1`, binary128 and MPFR. The unchanged copy passes both tests.

| Mutation | Failing test |
| --- | --- |
| $\gamma$ and $1-\gamma$ of alpha only; alpha block also for beta; elements of $\gamma$ squared | `rdm-executable-oracle`, `rdm-executable-failures` |
| Removed alpha and beta exchanged in the block names of $\gamma$ and $1-\gamma$ | `rdm-executable-oracle` |
| Limits: every trace with order 1; every contraction with order 2; no scale of the energy; norm 1 for P, Q, G; rule of P, Q, G for T1, T2, T2' | `rdm-executable-failures` |
| Alpha population for both transition traces; overlap within a label not measured | `rdm-executable-failures` |
| Columns of earlier labels not subtracted from the memory of a solve | `rdm-executable-failures` |

**Runs.** Release build with binary128 and MPFR, one BLAS thread, shared host: `rdm-executable-oracle` 5.4 s (mpmath 1.3.0, not skipped),
`rdm-executable-failures` 0.9 s, `rdm-executable-edges` 0.4 s, all passed.

**Final runs.** 2026-12-24, by the maintainer's assistant (Claude Code) on the final sources: the tests of `rdm`, `ci` and `io` without
`ci-precision-nehalem`, and the tests of the other programs that write files (SCF, integrals, symmetry, gradient, optimization, frequencies,
MP2; none of them a regression). GCC Debug with sanitizers 67 of 67, Clang Release 67 of 67, GCC with binary128 and MPFR
88 of 88 in Debug with sanitizers and 88 of 88 in Release. No compiler warning. `ci-precision-nehalem`, the regressions and part F remain.

<a id="record-part-f"></a>
## Implementation record, part F

2026-12-24. Regression cases, samples, external comparison and the re-reading of the manual, with AI assistance (Pi, Claude Opus 5.6). No program
code, formula, rounding limit or tolerance of the program changed, and no fault of a program was found. The work was interrupted once and
continued from the same files.

**Regressions.** 18 [cases](../../regressions/M000008/README.md) in the nine families of the [table](#regression-cases), all with existing
geometries. `density-precision` runs in four scalar types, the others in binary64: 21 runs. The references come from a clean build of `bf27b53`;
they are change detectors, not verification evidence. What is compared, and the tolerance, are in the
[harness design](../design/regression-harness.md#density-checks).

| Build | Regressions and check of their files | Longest case |
| --- | --- | --- |
| Release, binary128 and MPFR | 22 of 22 | `density-fci-water` 2.5 s |
| Debug with sanitizers | 20 of 20 | `density-fci-water` 8.4 s |

No case needs the label `long`. The three samples failed in the first run of each build, because CTest had not been told that they need the program
`mahoqc-ci`; after the correction of [`CMakeLists.txt`](../../CMakeLists.txt) they and the check of the sample files passed in both (4 of 4). The two
builds with Clang and with Debug, binary128 and MPFR were not used for this part.

**The harness detects changes.** `test_density_checks` in [`test_regression_tools.py`](../../tests/test_regression_tools.py) alters copies of
the archive of `density-casci-water`. Detected: a natural occupation, the lowest eigenvalue of a condition and of one
block, a trace, an exact trace, the state of a check, a missing check, file or pair, the norm and trace of a pair, and one bit of a packed file, by its checksum and,
with a matching new checksum, by its norm. Accepted, as intended: another rounding defect, and the opposite sign of a transition matrix. The whole
test program passed (Release build, 18.8 s).

<a id="external-rdm-results"></a>
**External comparison.** One run of [`compare-rdm.py`](../../tools/blackbox/compare-rdm.py), PySCF 2.15.1 and NumPy 2.5.5, exit status 0. The
[limits](#external-rdm-limits) were written before it and have not changed since. Largest differences:

| Quantity | Water full CI | Water CASCI, two roots | O2 triplet full CI | Water CISD |
| --- | ---: | ---: | ---: | ---: |
| Isolation $g$, hartree | 0.396 | 0.400, 0.0426 | 0.229 | at least 0.395 |
| Energy, hartree | $2.3\times10^{-13}$ | $3.8\times10^{-13}$ | $3.7\times10^{-13}$ | $2.0\times10^{-13}$ |
| Spin-summed order 1 | $1.8\times10^{-13}$ | $1.9\times10^{-13}$ | $1.5\times10^{-13}$ | $1.9\times10^{-8}$ |
| Spin-summed order 2 | $3.5\times10^{-13}$ | $3.9\times10^{-13}$ | $3.0\times10^{-13}$ | $4.3\times10^{-8}$ |
| Spin-summed order 3 | $7.1\times10^{-13}$ | $4.0\times10^{-13}$ | not compared | not compared |
| Spin-summed order 4 | $1.4\times10^{-12}$ | $4.0\times10^{-13}$ | not compared | not compared |
| Spin blocks of orders 1 and 2 | $9.4\times10^{-14}$ | $1.0\times10^{-13}$ | $8.1\times10^{-14}$ | not documented |
| Natural occupations | $1.2\times10^{-14}$ | $1.9\times10^{-13}$ | $1.0\times10^{-14}$ | $5.1\times10^{-9}$ |
| Lowest eigenvalues of $\gamma$, $1-\gamma$, P, Q, G | $5.8\times10^{-15}$ | $7.3\times10^{-15}$ | $1.9\times10^{-14}$ | not compared |
| Pair: symmetric part; singular values | | $6.8\times10^{-14}$; $2.3\times10^{-14}$ | | |

The CISD differences are larger; they lie within the limit fixed for an iterative external solver ([clarification](#external-rdm-clarification)). The tool can fail: in scratch copies it returned status 1 for one changed external element of order 2, of a spin block and of order 4,
and for an external matrix of half the normalization. The [M7 comparison](ci.md#external-ci), whose
[tool](../../tools/blackbox/compare-ci.py) was edited for shared use, was run again and passed with its limits unchanged.

**Not shown by the external comparison.** T1, T2 and T2'; the index that is the creation index of a transition matrix; ROHF CISD; frozen
orbitals; spin-resolved matrices of orders 3 and 4; labels and projections below the maximum. The [verifier](#independent-verifier) and the
module tests cover these.

**Manual.** Every page was read again against the code. The examples of the manual and the inputs of all samples were run with the programs of
`bf27b53`, and quoted messages were searched in the sources. Out of date were only the list of test labels and links that stopped at M7. The command that runs all
regressions up to a milestone was not executed; it is part of the closure.

<a id="record-part-f-fixes"></a>
### Corrections, part F

2026-12-24, after the review (Pi, Claude Opus 5.6) and the judgement (Pi, GPT-6.3 Astra), by Pi, Claude Opus 5.6. No wrong number was found, and no program,
equation, limit, case or reference changed. The text above is the state before the review.

**Harness.** The first version of the [density checks](../design/regression-harness.md#density-checks) compared the states of the checks, but accepted lost or wrong
records. Each change below was made on a copy of an archive, given to the checks as the output of a run, with a new checksum where a file changed:

| Change | First version | Corrected |
| --- | --- | --- |
| One applied limit of `rdm_spin` removed (binary64); one or all of `rdm_eigenvalue` removed, or one with a wrong label (binary64 and binary32) | accepted | detected |
| One or all `contraction_defects` removed | accepted | detected |
| A `passed` trace check with the value 1; the limit of that check alone $10^{9}$ | accepted | detected |
| `density-fci-labels`: elements of the pair 0, 2 in the file of 0, 1 | accepted | detected |
| A tenth of the squared norm of a pair moved from one spin to the other | accepted | detected |
| Opposite sign of a packed state file | accepted | detected |
| Unchanged archive; opposite sign of a pair | accepted | accepted |

The norm tolerance is now applied to the norm itself: the first version compared squares, which near zero allowed far more than the
documented $t$. The packed layout is read only for files of `ci.density`, and a case without it evaluates nothing of these checks; the
[tests](../../tests/test_regression_tools.py) show both. These checks do not see every change of an element; the [verifier](#independent-verifier) compares elements.

**Runs after the corrections.** Release with binary128 and MPFR: 21 of 21 regressions, 3 of 3 samples and `regression-tools-tests`. Debug with sanitizers: 19 of 19
regressions, 3 of 3 samples and `regression-tools-tests`. No other suite was run.

**Mutations of the external tool.** Its first four scratch mutations ended with status 2, because the scratch copy lacked the basis data: a failed setup, not a
detection. After the setup was corrected each of the four gave status 1, as reported above.

**Guard of the external tool.** [`compare-rdm.py`](../../tools/blackbox/compare-rdm.py) now stops if the number or order of the roots with matrices is not
the expected one, if the external solver returns fewer levels than requested, or if two CASCI roots match one level. Solver settings, matching and limits
are the same. The guarded version ran once on 2026-12-24 (by Claude Code) with the programs of a clean Release build of `bf27b53`: exit status 0, and every printed
difference equal to that of the version before it. A scratch copy in which the list of roots with matrices is emptied stops with "root count" and status 1.

<a id="external-rdm-clarification"></a>
**What the external comparison rests on** (added 2026-12-24; the [limits](#external-rdm-limits) are unchanged). The table is the run of
the implementer; the reviewer repeated it separately with the same output.

- *Spectrum.* The limits speak of the complete spectrum. The tool asks for all 36 levels only for CASCI. For full CI it asks for the lowest 8, of 441
  for water and 1200 for O2. That `pspace_size` equals the dimension is a setting and no evidence of what the solver does inside.
  The matched full-CI roots are the lowest levels, so the next level is enough for their isolation. For CISD the second full-CI level minus the CISD energy
  is a lower bound of the gap by interlacing.
- *Isolation* in the table is the distance from the **MahoQC** energy to the second nearest external level. It differs from the spacing of the external levels by at most the energy
  difference, which is negligible here.
- *Orbitals.* The projectors of the occupied and inactive spaces and the overlap rotation of the active ones match subspaces; nothing is
  fitted to the matrices. The CASCI has three inactive orbitals; the other comparisons have none.
- *CISD.* The energy tolerance of the external solver entered the limit as a budget. It is not a proven bound of the vector error, nor a demonstrated cause of the
  larger differences ($4.293\times10^{-8}$ at order 2, limit $1.2\times10^{-5}$); they are only consistent with it.
- *Pair.* The tool calls `trans_rdm1s`, one matrix for each spin. The API page puts the creator on `q`, the user guide on `p`, for `trans_rdm1` and its sum
  over spins. Compared are the symmetric parts, with one common sign for both spins, and the singular values of each spin. Which index is the creation
  index has no external check.

<a id="closure-run"></a>
## Closure run, 2026-12-24

By Claude Code, on the part F tree. The product code is that of `bf27b53`. This record and the status text of the roadmap changed afterwards, and the [version text](#closure-ci).

**Whole suites.** All default tests, with the regressions of M0 to M8, ran once in each configuration with `ctest -j2`, nice 19 and one BLAS thread,
one configuration after another on the shared six-core host. No test failed, was skipped or was repeated, and the builds gave no compiler warning.

| Configuration | Passed / total | Regressions | Suite wall time (s) |
| --- | ---: | ---: | ---: |
| GCC Debug with sanitizers, two types (`pi-dev`) | 437/437 | 170 | 2401.38 |
| Clang Release, two types (`pi-clang`) | 437/437 | 170 | 358.38 |
| GCC Debug with sanitizers, all types (`pi-full`) | 615/615 | 265 | 4499.43 |
| GCC Release, all types (`pi-full-release`) | 615/615 | 265 | 475.35 |

<a id="closure-comparison"></a>
**Outputs without `ci.density`.** Clean GCC Release builds of `0d8fc70` (before M8) and `bf27b53` were compared on the inputs of all regression cases and
samples of M1 to M7, in every type with a reference, and for M6 and M7 also in binary128 and MPFR: 361 runs. Compared were the exit status, the
error stream, the side-car files and the output document apart from the revision, the times and the data path.

- 346 runs are equal.
- 12 MP2 runs in MPFR differ only in `peak_payload_bytes`, by the factor 9/8, and one refused MPFR run (`ci-errors-memory`) only in the bytes its message
  names. Both are the intended effect of `bf27b53`, which counts the whole size of an MPFR number.
- The first run of the comparison was wrong for two inputs: it did not create the output directory of two integral samples, and
  it used the wrong program for `sym-rohf-oxygen-counts`. Repeated by hand with the directory and with `mahoqc-scf`, all three are equal.

<a id="installation-audit"></a>
**Installation page.** The commands of the [installation page](../manual/installation.md) ran from the checkout with these results:

| Command | Result |
| --- | --- |
| Developer preset: configure, build | Passed, no warning; 437 tests listed |
| Release build with four types: configure, build, `cmake --install` | Passed, no warning; the ten executables, basis-set and isotope data are at the documented paths |
| Installed `mahoqc-frequencies` on the sample `freq-rhf-water-sto3g`, both data variables unset | Exit status 0; data found next to the installation; revision label `f1575f6` in the output |
| `run-regression.py --case ci-precision --scalar-type binary32` | 1 of 1 passed |
| `run-regression.py --milestone M8 --enabled-types binary64` | 118 of 118 passed |
| Build with long tests: configure, build | Passed, no warning; 19 tests with the label `long` listed |
| Label selections | `-L M3` lists 83 tests and `-L regression` 266 in the Release build |

Substitutions and limits of this audit:

- `ctest` without a selection, `-L M3` and `-L regression` were only listed in the new trees, because the same tests had just passed in the four suites above.
- The MPLAPACK installation of this host was not made by `build-mplapack.sh` and has no build manifest, so the printed `sed` command found no file. The
  revision was given by hand. The CI jobs with MPLAPACK build it with the script and read the manifest with the same command.
- The builds used at most four processes.
- The long tests were not run here, except `mp2-oracle-regeneration` and `mp2-oxygen-113`, which passed in a Release build with four types.
  All 19 passed in the CI job `long`, below.

<a id="closure-ci"></a>
**CI of the part F commit `cf2ad69`.** The run of the push,
[51529488710](https://github.com/nakatamaho/mahoqc/actions/runs/51529488710), succeeded in every job (Clang 437 of 437 tests, both
four-type jobs 615 of 615). The job `long`, started by hand in the
[run 51529502360](https://github.com/nakatamaho/mahoqc/actions/runs/51529502360), passed 19 of 19 in 2718 s of test time. It configures, builds and selects
as the installation page prints for the long tests, in the build directory `build`, and through `tools/ci/run-ctest.sh`.

**Version text.** After these runs `provenance.version` changed from the constant `0.0.0` to the commit date and the milestone
([record](io.md#version-text)). Only its own tests were run for this change; no whole suite was repeated.

<a id="closure-timing"></a>
**Times above the target.** Other work used most of the processors; sampled one-minute loads were between 4.5 and 6.3. The table lists every test above the
[roughly 30 s target](README.md#test-run-time) in at least one configuration, in CTest wall seconds; bold marks the values above 30 s and a dash a test
not registered there. In Release only `rdm-ci-states-oracle` and, with Clang, `regression-tools-tests` are above it. No test was
shortened, relabelled or dropped. On 2026-12-24 the owner accepted these 66 tests as an exception for this run only,
because of the load.

| Test | `pi-dev` | `pi-clang` | `pi-full` | `pi-full-release` |
| --- | ---: | ---: | ---: | ---: |
| `scf-symmetry-split-24` | **716.53** | 25.94 | **585.06** | 18.82 |
| `scf-symmetry-split-53` | **675.58** | 28.07 | **562.24** | 18.82 |
| `scf-symmetry-molecules-512` | – | – | **285.29** | 24.79 |
| `rdm-ci-calibration` | **74.53** | 3.85 | **284.63** | 24.27 |
| `regression:scf-rhf-water-ccpvdz:mpfr-256` | – | – | **281.40** | 21.18 |
| `scf-symmetry-molecules-256` | – | – | **246.94** | 11.98 |
| `scf_gradient-executable-references-mpfr-256` | – | – | **237.56** | 9.84 |
| `rdm-ci-density-mpfr` | – | – | **212.64** | 14.20 |
| `scf-symmetry-benzene-24` | **207.31** | 7.49 | **202.56** | 5.50 |
| `scf-symmetry-benzene-53` | **203.96** | 9.33 | **206.47** | 7.05 |
| `scf-symmetry-restart-512` | – | – | **199.95** | 7.64 |
| `regression:sym-rhf-ethylene:mpfr-256` | – | – | **182.97** | 10.31 |
| `rdm-ci-states` | **93.75** | 2.36 | **178.57** | 6.82 |
| `rdm-ci-states-mpfr` | – | – | **164.05** | 18.77 |
| `scf_gradient-executable-invariance-mpfr-256` | – | – | **160.27** | 5.93 |
| `scf_gradient-typed-mpfr-256` | – | – | **158.56** | 9.00 |
| `regression:sym-detect-icosahedron:mpfr-256` | – | – | **155.09** | 8.68 |
| `scf_gradient-typed-mpfr-512` | – | – | **151.56** | 16.76 |
| `rdm-ci-density` | **104.36** | 4.93 | **120.24** | 6.26 |
| `regression:ci-fci-water-off:binary64` | **88.91** | 1.29 | **118.17** | 1.14 |
| `optimize-executable-water-binary128-113` | – | – | **111.82** | 20.41 |
| `scf-symmetry-restart-256` | – | – | **101.75** | 4.98 |
| `rdm-ci-calibration-high` | **70.01** | 5.99 | **92.05** | 6.73 |
| `rdm-ci-density-memory` | **42.14** | 2.64 | **90.94** | 15.45 |
| `scf_gradient-executable-contract-mpfr-256` | – | – | **84.88** | 3.92 |
| `symmetry-focused-256` | – | – | **75.75** | 6.00 |
| `scf_gradient-executable-references-631g-binary128-113` | – | – | **72.13** | 11.25 |
| `rdm-ci-states-memory` | 17.68 | 0.44 | **69.50** | 10.78 |
| `optimize-executable-ammonia-binary64-53` | **67.74** | 3.09 | **68.25** | 2.18 |
| `symmetry-focused-512` | – | – | **62.36** | 7.15 |
| `scf_gradient-executable-references-631g-binary64-53` | **57.45** | 3.83 | **50.41** | 1.49 |
| `optimize-executable-water-binary64-53` | **54.49** | 3.14 | **56.35** | 1.93 |
| `rdm-ci-oracle` | **56.33** | 6.53 | **46.23** | 3.93 |
| `optimize-executable-open-shell-binary128-113` | – | – | **55.06** | 10.35 |
| `rdm-ci-states-oracle` | **35.65** | **49.92** | **54.77** | **33.01** |
| `scf_gradient-executable-references-631g-binary32-24` | **53.19** | 2.20 | **44.45** | 1.51 |
| `regression:ci-fci-o2-singlet:binary64` | **51.39** | 1.40 | **43.72** | 0.78 |
| `regression:scf-rhf-water-631g:mpfr-256` | – | – | **50.42** | 3.00 |
| `optimize-executable-contract-mpfr-256` | – | – | **50.40** | 2.24 |
| `regression:ci-precision:mpfr-256` | – | – | **50.01** | 4.41 |
| `rdm-ci-calibration-states` | 22.34 | 3.42 | **45.16** | 9.76 |
| `frequencies-uhf-oh-sto3g` | **44.74** | 1.30 | **33.75** | 1.26 |
| `optimize-executable-open-shell-binary64-53` | **44.63** | 2.11 | **30.67** | 1.10 |
| `scf_gradient-executable-invariance-binary32-24` | **43.93** | 0.97 | 19.14 | 0.79 |
| `optimize-executable-water-binary32-24` | **43.45** | 1.98 | 28.28 | 0.93 |
| `frequencies-rhf-water-sto3g` | **43.28** | 4.11 | **37.56** | 1.35 |
| `regression-tools-tests` | **42.85** | **35.46** | 25.98 | 22.27 |
| `regression:freq-rhf-water-sto3g:binary64` | **42.22** | 2.83 | **40.18** | 1.40 |
| `frequencies-contract-mpfr` | – | – | **40.13** | 1.97 |
| `symmetry-species-poly-53` | **39.18** | 25.64 | **31.56** | 17.61 |
| `optimize-executable-small-mpfr-256` | – | – | **38.69** | 1.72 |
| `ci-oracle-hamiltonian` | 20.81 | 3.39 | **37.83** | 3.08 |
| `integrals-derivatives` | 5.50 | 0.15 | **36.70** | 1.47 |
| `regression:freq-uhf-oh-sto3g:binary64` | **36.13** | 0.97 | 21.81 | 0.71 |
| `frequencies-boundaries` | **35.39** | 1.26 | 26.19 | 0.78 |
| `scf-symmetry-restart-53` | **35.12** | 1.43 | 23.26 | 0.87 |
| `rdm-executable-files` | 9.39 | 1.07 | **34.15** | 4.32 |
| `symmetry-species-poly-24` | **33.81** | 21.70 | 28.67 | 16.27 |
| `optimize-executable-ammonia-binary32-24` | **32.72** | 1.90 | **33.72** | 1.12 |
| `symmetry-requests-24` | **32.45** | 0.93 | 22.34 | 0.76 |
| `symmetry-species-axial-53` | **32.44** | 18.41 | 22.39 | 12.72 |
| `scf_gradient-executable-invariance-binary64-53` | **32.05** | 0.91 | 21.44 | 0.82 |
| `regression:sym-uhf-o2:mpfr-256` | – | – | **31.88** | 1.98 |
| `symbolic-derivative-integrals` | **31.62** | 26.96 | 17.35 | 15.59 |
| `scf-symmetry-oracle-512` | – | – | **31.45** | 2.39 |
| `scf-executable-binary64-53` | **31.26** | 2.99 | 19.62 | 0.92 |

<a id="closure-open"></a>
**Acceptance.** The owner accepted M8 on 2026-12-24, after this evidence. Nothing is open for M8. The second reading of the sources was made by an AI;
no human reading is claimed. Orders 3 and 4 have no external comparison.
