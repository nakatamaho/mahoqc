# Verification of the reduced density matrices

Plan for M8, reviewed and judged on 2026-12-23, awaiting owner approval; no
implementation exists and no result below is claimed. It covers the [derivation](../derivations/rdm/rdm.md), the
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

`tools/symbolic/verify_rdm.py` (part A) verifies the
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

`tools/reference/rdm-oracle.py` uses the Python standard library, and `mpmath` where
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
([question 3](../notes/rdm/m8-rdm-notes.md#open-questions)). The order is not to be
inferred by trying permutations until the numbers agree. Limits are fixed and recorded here before the first run;
they must account for the two independently converged orbital sets and for the
first-order sensitivity [`RDM-EQ-023`](../formulation/rdm/rdm.md#rdm-eq-023).

<a id="implementation-acceptance"></a>
## Implementation acceptance

Every part runs the suites without `regression:*` once in each of the four build
configurations, the repository checks and its mutations, and shows unchanged M7
outputs. The whole suites run at closure. No part has been implemented.
