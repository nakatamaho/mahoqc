# Verification plan for `scf`

The implementation records cover [part A](#implementation-record) (RHF and
DIIS), [part B](#implementation-record-part-b) (UHF), and
[part C](#implementation-record-part-c) (ROHF), and
[part D](#implementation-record-part-d) (regressions, samples and external
cross-check). The step between M9 and M10 is at the end: [plan](#metric-step),
[results](#metric-results) and [closure run](#metric-closure). The [length of the DIIS history](#diis-history) (2026-12-28) follows it. Keep results of the three verification layers
separate, as in [M2](integrals.md). Parts A–C must each verify their formulation
and implementation before D freezes reference values.

<a id="source-fidelity"></a>
<a id="m14-steps-with-lowered-occupied-levels"></a>
## M14: steps with lowered occupied levels

The [`nddo-components` test](../../modules/nddo/tests/test_components.cpp) checks
[`SCF-EQ-151`](../derivations/scf/hartree-fock.md#scf-eq-151) on four UHF steps
at each shift (0 and 2 hartree), on triplet formamide for each of MNDO, AM1 and
PM3 in every enabled real type. It compares the physical energy change with
the bound using the two spin projectors and allows rounding at the energy
limit. At 2 hartree it also checks that the energy does not rise beyond rounding.
The steps use [`SCF-EQ-051`](../formulation/scf/hartree-fock.md#scf-eq-051) in
`nddo`, not in the `scf` solver.

[`verify_scf_level_shift.py`](../../tools/symbolic/verify_scf_level_shift.py)
(`symbolic-scf-level-shift`) checks the quadratic energy expansion, the
projector trace identity and the bound in exact rational arithmetic on
paired and unequal spin projectors, both with a gap and with tied shifted
levels. The examples check strict inequality and equality; the general
proof is in the derivation.

## Source fidelity

For the equation-by-equation source scope see the [working notes](../notes/scf/m3-scf-notes.md#sources-consulted).
Review three normalization traps: the factor two in the RHF AO density,
Pople–Nesbet exchange with a unit-occupation spin block, and the half weighting
of the open projector in Roothaan (1960) Eq. (36). Compare the complete ROHF
operator (including diagonal blocks), not merely whether it has the correct
stationary conditions. Check that the residual and extrapolated operators
refer to one fixed orthogonal coordinate frame, as required by Pulay (1982).

The documents review of 2026-12-11 checked the sign of the open-shell term
and the half weights in Roothaan (1960) Eq. (36) on the rendered page, and
checked the [derivation of the full coupling operator](../derivations/scf/hartree-fock.md#rohf-high-spin-determinant-and-the-single-coupling-operator),
including its diagonal blocks. Separately, the part C review checked the
implementation against independent direct ROHF minimization and found
agreement within `1.2e-12` hartree. This numerical check is not a source-page
check.

<a id="mathematical-correctness-proposed-checks"></a>
## Mathematical correctness checks

Use exact SymPy matrices and integral symbols constrained only by real ERI
permutations. Compare the determinant expectation against the trace expression
and differentiate with respect to trial rotations: verify
[`SCF-EQ-101`](../derivations/scf/hartree-fock.md#scf-eq-101) to
[`RHF-EQ-101`](../derivations/scf/hartree-fock.md#rhf-eq-101) and the
variations [`RHF-EQ-102`](../derivations/scf/hartree-fock.md#rhf-eq-102),
[`UHF-EQ-101`](../derivations/scf/hartree-fock.md#uhf-eq-101). Use independent
opposite-spin orbitals and a nonsingular, nonidentity metric. For ROHF vary
one rotation in each of the three distinct interclass planes and check its
energy derivative against the corresponding commutator entry; separately
assemble the source exchange coupling from individual orbital outer products
and compare every block to [`ROH-EQ-002`](../formulation/scf/hartree-fock.md#roh-eq-002).
Confirm the limit with no open orbitals. For the spin diagnostic independently
apply spin ladders to determinants in a tiny orthonormal spin-orbital basis,
including rotated alpha and beta orbitals; compare to
[`UHF-EQ-004`](../formulation/scf/hartree-fock.md#uhf-eq-004). Include
identical, orthogonal and partially overlapping occupied spaces and an empty
beta space.

Check orthogonalizer and commutator identities using an exact rectangular
example whose discarded coupling to a retained state is nonzero. Confirm
projected stationarity without demanding a zero full AO residual. Check
[`DII-EQ-002`](../formulation/scf/hartree-fock.md#dii-eq-002) against the
derivative of a least-squares problem eliminated to the affine hyperplane,
using cases with unique, nonunique and exactly cancelling errors (including
singular Gram but nonsingular bordered matrix).

<a id="independent-oracles-proposed"></a>
## Independent oracles

- **A:** For minimal-basis H2 (identical one-function shells on the two
  nuclei), use exchange-of-centres symmetry. Normalize the even and odd
  combinations analytically with the AO metric. The paired even orbital is
  a stationary determinant. Evaluate $2h_{ii}+(ii|ii)+E_{\mathrm{nuc}}$ in
  mpmath using independent M2 integral oracles or exact toy integrals, not a
  Fock contraction. Also evaluate the determinant along a one-angle rotation
  of the even/odd pair to distinguish competing stationary points. Check both
  the selected branch and components. Do not assume the even branch is the
  unrestricted minimum at stretched bond distances.
- **B/C:** In a three-orbital model with one closed electron pair and one
  additional alpha electron, minimize the explicit determinant expectation
  by rotating occupied subspaces directly in high-precision mpmath. For UHF
  vary the two spins independently; for ROHF vary a shared orthogonal frame.
  Use several initial rotations, compare energy derivatives by increasing
  precision and decreasing the finite-difference step, and independently
  check candidate branch energies. Construct a small model with a known
  minimizer (diagonal core with separated levels and zero ERIs) as a sanity
  check. A second SCF with the same extrapolation is not the primary oracle.

<a id="implementation-correctness-proposed"></a>
## Implementation correctness

- **A:** Test symmetry and positive metric, cutoff boundaries including
  tolerated and materially negative overlap eigenvalues, dropped count,
  insufficient rank, and projected stationarity after rank reduction. The
  trace $\operatorname{Tr}(PS)$ counts electrons and $PSP=2P$; test these and
  rotation invariance of the energy among occupied columns. Include a
  nontrivial DIIS trajectory, not only the stationary H2 guess: test start,
  pruning order, history cap, common rescaling, and plain-step fallback.
  Use duplicate and near-duplicate errors, exact cancellation, and large
  coefficients. Check the affine and bordered residual guards separately.
  Exercise nonfinite extrapolation from finite inputs and confirm that the
  newest physical Fock survives every retry. Compare accepted coefficients
  with an independent affine-nullspace least-squares oracle where unique.
- **B:** For a closed-shell solution with the same occupied subspace verify
  RHF = UHF in total/density-resolved energies and $P^\alpha=P^\beta=P/2$.
  In the open-shell cases test each spin trace and unit-occupation
  idempotency, both physical spin residuals, joint DIIS with opposite signed
  errors that would cancel if added, and the spin diagnostic.
- **C:** Check nested projectors and spin counts, the spin-summed trace, all
  unequal-class commutator blocks, and spin purity. Check that rotations
  within each occupation class leave energy and densities unchanged. Check
  returned eigenvalues against the independently formed Roothaan block
  spectrum. Check ascending filling at separated eigenvalues and use the
  cross-class degeneracy test below. In the same retained space and at the
  same spin counts,
  the minimum ROHF energy is no lower than the minimum UHF energy: the
  ROHF determinants are a subset of the UHF search space. Test the inequality
  with known minima or independently located branches; for any ROHF
  determinant, evaluation as UHF with its nested orbitals must give the same
  energy. Arbitrary converged stationary roots need not satisfy the ordering.
- **All:** Independently reconstruct energy and residual from returned
  coefficients; check both stopping tests against physical history, not
  DIIS history, and check the metric and occupation counts. Include cap
  exhaustion, invalid RHF multiplicity, malformed thresholds, valid restart
  with changed run controls, mismatched method/type/atom and shell order or
  data digest, and corrupted side-cars. Test a restart outside the retained
  span and a restart with a failed occupied Gram check; neither can be
  repaired. Check that equivalent parsed numbers with different decimal
  spellings match. Replay the two-run archive example after removing the
  first archive. Check first-index-fastest and per-spin shape under all
  enabled scalar encodings. Compare stable subspaces or densities rather
  than degenerate or phase-dependent columns. Use one-thread runs.

<a id="occupation-and-spin-counterexamples"></a>
### Occupation and spin counterexamples from the M3 review

- **ROHF cross-class degeneracy:** Use three orthonormal AOs, two alpha
  electrons and one beta electron. Take the core diagonal to be $(-2,-1,3)$
  and the only nonzero ERIs to be $(00|00)=(11|11)=2$, with zero-based AO
  labels and no nuclear term. The core guess closes orbital 0 and opens 1.
  Its energy is $-3$ hartree and its physical coupling operator is diagonal
  with entries $(0,0,3)$. The residual vanishes. Check the returned in-class
  energies against this spectrum and verify that the returned spin densities
  still represent the aligned determinant. Rotate the first two columns
  by 45 degrees in the eigensolver output for that same operator and fill in
  the returned order. This is still an allowed eigenbasis, but now the
  beta projector has diagonal entries $(1/2,1/2,0)$ instead of $(1,0,0)$ and
  the energy is $-2.5$ hartree. Verify these values by direct determinant
  evaluation. Control the two valid eigenbases in the test; do not expect a
  particular library to return the rotated columns. This is an occupation
  ambiguity, not a test of minimum finding.
- **UHF symmetric core guess:** In a two-site orthonormal basis put zero on
  the core diagonal, $-0.2$ hartree on both hopping entries and $2$ hartree
  on each on-site repulsion $(00|00)$ and $(11|11)$. All other ERIs and the
  nuclear term are zero. With one electron of each spin the core guess
  doubly fills the even combination. Its one-electron energy is $-0.4$
  and its opposite-spin repulsion is $1$, giving a stationary energy of
  $0.6$ hartree. Verify equal spin densities and residuals along the
  unperturbed path. A trial determinant with the alpha and beta electrons
  localized on different sites has zero hopping expectation and zero
  repulsion. Its energy of zero proves that the symmetric result need not
  minimize the unrestricted energy; it is not a new guess option.

<a id="precision-per-type-proposed"></a>
### Precision per type

Test binary32, binary64, and available binary128 and MPFR instantiations
(including two MPFR precisions). Defaults and accepted residuals must use the
actual working precision. For invariants on controlled inputs estimate
rounding from dot-product length, operand norms and metric condition (for
example with the accumulated error factor $m u/(1-m u)$ for length $m$ and
unit roundoff $u$, with $m u<1$). Keep those
rounding comparisons separate from the algorithmic cutoff and the user
convergence tolerances. Compare wider types to the high-precision oracle at
matched rank and branch; vary oracle precision until its own uncertainty is
below the acceptance budget. Do not equate the energy-change threshold to
an error bar.

The acceptance review of 2026-12-11 accepted the representative independent
oracles ([H2 and HeH+ for RHF](#paired-determinant-oracle),
[H, Li and OH for UHF](#unrestricted-determinant-oracle) and [for ROHF](#implementation-record-part-c)),
together with the [production calibration against MPFR-512](#scf-05-calibration)
and the [PySCF comparison](#black-box-comparison), as evidence for the
larger named cases. The MPFR production run is not an independent oracle.
Tightened executable checks are representative, not a sweep of every case.

The [near-cutoff model](#near-cutoff-two-ao-model) uses prescribed spectra
for the gate and exact analytic Fock and density values instead of a
numerical high-precision comparison. It separates the effect of dropping
a mode from iteration stopping error. When the MPFR metric guard refuses
the retained space, there is no measured projected Fock or density error.

The binary32 cross-type budget was approved by the owner on 2026-12-11.
For the finite M3 binary32 regression set require successful convergence
with default thresholds and $|E_{32}-E_{64}|\le 256\epsilon_{32}|E_{64}|$,
where $\epsilon_{32}=2^{-23}$ is spacing at one. This is about $3.05\times10^{-5}$
relative: 256 spacings leave room for M2 integral formation, AO
contraction and metric/eigensolver rounding plus finite SCF convergence on
these small molecules. It is an empirical acceptance budget, not a derived
bound or a promise for arbitrary inputs. Verify both runs use the same
retained rank and physical branch before attributing a difference to
rounding; report both if not. Record energy differences, final residuals,
ranks and iterations. No loosening after a disagreement without investigation
and owner review.

<a id="part-d-regressions-and-samples-proposed-instances"></a>
<a id="part-d-regressions-and-samples"></a>
## Part D regressions and samples

Under `regressions/M000003/`, use the existing [regression policy](../../regressions/README.md).
Use the shared [H2](../../regressions/molecules/h2.xyz) and
[water](../../regressions/molecules/water.xyz) geometries. All cases are
neutral, with spherical functions. H2 and water are singlets; OH and Li are
doublets.

| Case directory | Part for solver and calibration | Basis |
| --- | --- | --- |
| `scf-rhf-h2-sto3g` | A | STO-3G |
| `scf-rhf-h2-631g` | A | 6-31G |
| `scf-rhf-h2-ccpvdz` | A | cc-pVDZ |
| `scf-rhf-water-sto3g` | A | STO-3G |
| `scf-rhf-water-631g` | A | 6-31G |
| `scf-rhf-water-ccpvdz` | A | cc-pVDZ |
| `scf-uhf-oh-sto3g` | B | STO-3G |
| `scf-uhf-li-sto3g` | B | STO-3G |
| `scf-rohf-oh-sto3g` | C | STO-3G |
| `scf-rohf-li-sto3g` | C | STO-3G |

Place O at the origin and H on the positive $z$ axis, separated by 1.85
bohr. This is a rounded length chosen by the project, not a literature
geometry. Use a constructed provenance record with no reference. Serialize
it to the harness's angstrom XYZ using the [project conversion](../design/units-and-constants.md)
and record the conversion. Put Li at the origin and record that construction.

Use the existing [STO-3G Li import](../design/basis.md#source-and-format).
The source and `build/pi-dev` copies checked during review fixes both match
the provenance SHA-256
`6e9edeb7ae5ee1c4155dbc84b8bad9b74f07077f8136c7531f86d7f0d358b638`.
Element 3 has a three-primitive core $s$ shell and a three-primitive combined
$s,p$ entry with two coefficient columns. M2 reads coefficients for normalized
primitives and then normalizes contractions. Verify the active digest and
that convention again in Part D; do not reimport.

Each case has `input.json` and `comparison.json`; there is no separate
`case.json` or manifest in the current harness. Use `mahoqc-scf` and list
expected success for binary32, binary64, binary128 and MPFR at 256 bits via
the type keys in the comparison specification. Exercise a second MPFR
precision of 512 bits in the separate precision checks. Use per-type self-references as
change detectors (record the commit, scalar type and constants set). Use
separate records for matched black-box results and any applicable published
numbers. Where an expected-error fixture fits the
harness, use `expected_errors`, not a self-reference for a failure.

Compare the following paths using the [calibrated per-type margins](#implementation-record-part-d):

| Path(s) under `results` | Comparison |
| --- | --- |
| `energy.total`, `energy.one_electron`, `energy.two_electron`, `energy.nuclear_repulsion` | Each scalar in hartree |
| `electron_counts.n_alpha`, `electron_counts.n_beta`, `orthogonalization.ao_count`, `orthogonalization.retained_count`, `orthogonalization.dropped_count` | Exact integers |
| `densities.total`; also `densities.alpha`, `densities.beta` for UHF/ROHF | AO density matrices on the same branch and in the same AO order |
| `spin_squared` for UHF/ROHF | Dimensionless spin diagnostic |

Do not freeze MO signs, columns of degenerate Li virtual orbitals, or the
iteration history. In a separate cross-type check, run the same ten inputs
under binary32 and binary64 with defaults. Verify matching rank, occupation
counts and occupied spin projectors (from the densities in a common metric),
then apply the cross-type energy budget above. Report branch mismatch as
such, not as a rounding discrepancy. The ordinary harness compares each
type to its own reference. Assign speed labels only after measurement, by
the harness [Release CPU-time rule](../design/regression-harness.md#measuring-the-speed).

Named negative and cutoff tests: `scf-rhf-h2-iteration-cap`
(nonconvergence with a nonstationary fixture), `scf-rhf-h2-doublet` (charged
H2 with valid doublet counts; RHF rejection), `scf-uhf-li-singlet` and
`scf-rohf-li-singlet` (odd-electron parity), `scf-uhf-h2-doublet` and
`scf-rohf-h2-doublet` (even-electron parity); typed/fixture checks
`scf-overlap-cutoff-neighbors`, `scf-overlap-retained-ill-conditioned`,
`scf-overlap-insufficient-rank`, `scf-restart-bad-metric`,
`scf-restart-bad-checksum` and `scf-restart-replay`. Check errors by kind and
location, and verify the cutoff tests' rank and occupations separately from
convergence. Use independent toy fixtures when a shared geometry is not
appropriate.

Use the concrete sample names `scf-rhf-water-sto3g`, `scf-uhf-oh-sto3g`,
`scf-rohf-li-sto3g` and `scf-rhf-water-restart` under `samples/M000003/`.
Follow the [sample policy](../../samples/README.md). The restart sample has
its own core `input.json` and README. For example, the README can instruct
users to run the following from that sample directory (with `jq` installed).
The input sets `output.directory` to `.` or leaves it at the default:

```sh
mahoqc-scf input.json > first-result.json
jq '.method.guess = {kind:"restart",file:"first-result.json"} |
    .output.prefix = "restart"' input.json > restart-input.json
mahoqc-scf restart-input.json > restart-result.json
```

Use distinct prefixes for the two runs. No result or side-car is checked in,
and no sample depends on another sample's generated files.

<a id="black-box-comparison-proposed-protocol"></a>
## Black-box comparison protocol

Follow [M2](integrals.md#black-box-comparison): PySCF is a separate
validator, through its documented user interface only, never a dependency
or implementation authority. Record release, exact geometry/units, charge,
spin counts, basis name/version and function kind, requested convergence
settings, success state, and total energies in hartree. Disable symmetry
for comparability; tighten the reference convergence until total energies
are insensitive at the comparison scale. Supply the same explicit ordered
shell exponents and contraction coefficients through the documented input
interface, or verify the external basis against them using documented data.
Match representation, component order and phase conventions. Use documented
AO overlap output as an additional test of the AO mapping; do not infer basis
identity from matching energies. Map documented spin densities into the
common AO order and normalization, then compare occupied subspaces in a
common metric. Record rank, counts, and the spin projector differences as
branch evidence, not equal energy as a branch identifier. If the data or
branch cannot be matched, report the comparison as inconclusive. Do not
compare ROHF orbital energies across
canonicalization conventions. For binary64 the absolute limits approved by
the owner on 2026-12-11 are $10^{-8}$ hartree in total energy and $10^{-8}$
in UHF spin squared. These allow for finite convergence and external data
serialization; they are not a priori error bounds. Require a $10^{-7}$
projector branch gate, $10^{-10}$ relative overlap and kinetic identification
gate, and $10^{-10}$ hartree energy tightening gate. Record raw differences
and investigate discrepancies rather than tuning limits or overwriting
external reference values. A comparison involving
basis data that cannot be matched is not validation of the same problem.
The part D [comparison record](#black-box-comparison) reports the outcome.

<a id="proposed-decisions"></a>
## Owner decisions

The exact and small-model oracles, tolerance methodology, matched-branch
256-spacing binary32 budget, case/sample names and type coverage, spherical
representation, self-reference change-detector margins, and black-box
comparison protocol and limits were approved by the owner on 2026-12-11.
The scientific invariants follow from the formulation; they are not new
method options.

<a id="implementation-record"></a>
## Implementation record (M3 part A)

- **Source fidelity:** The implementation uses the committed M3 [source
  notes](../notes/scf/m3-scf-notes.md#sources-consulted), [derivation](../derivations/scf/hartree-fock.md),
  [formulation](../formulation/scf/hartree-fock.md) and [design](../design/scf.md).
  This is not a new literature review. The implementation and tests were
  AI-assisted; no other quantum chemistry implementation, source or
  library, or black-box numerical results were consulted during this work.
- **Mathematical checks:** [`verify_rhf.py`](../../tools/symbolic/verify_rhf.py)
  uses exact SymPy expressions for the paired spin expectation, AO contraction,
  constrained variation and commutator, and exact Galerkin and affine DIIS
  examples. This does not check the deferred UHF and ROHF equations.
- **Implementation checks:** [`test_scf.cpp`](../../modules/scf/tests/test_scf.cpp)
  tests the cutoff gate, projected stationarity, retained rank, known energy
  components and physical orbital energies, occupied rotations, bad occupied
  metric/span, and DIIS conditioning and retry (including duplicate errors,
  exact affine cancellation, eviction, and overflow in the trial operator).
  A four-AO model stops after one plain step, with physical Fock off-diagonals
  of 1 and 2 hartree in the trial occupation-class blocks. The test projects
  the analytically assembled physical Fock onto the returned orbitals and
  checks both blocks against the sorted reported energies, as well as the
  unchanged occupied projector. Neither returning the trial orbitals nor
  globally diagonalizing the physical Fock passes these checks.
  [`test_mahoqc_scf.py`](../../apps/scf/tests/test_mahoqc_scf.py) tests all enabled
  encodings, reconstructs the paired expectation and AO stationarity from
  returned quantities, and checks the HeH+ history against independently
  evaluated physical energies and fixed-frame projected residuals. Analytic
  two-by-two spectral projectors reconstruct the core guess and the first
  plain step; both rows of a loose two-evaluation run and the first, second,
  and final rows of the default run are compared. The tests also check both
  stopping gates, the default and overridden cap, error precedence, restart
  validation and replay without the source archive. CTest labels these
  `M3;scf`; calibration is separate and serial, not a default test.

<a id="paired-determinant-oracle"></a>
### Paired determinant oracle

[`scf-paired-oracle.py`](../../tools/reference/scf-paired-oracle.py) evaluates
[`RHF-EQ-101`](../derivations/scf/hartree-fock.md#rhf-eq-101) directly in a
one-angle occupied orbital for H2 and HeH+ (spherical STO-3G, separation
1.4 bohr). H2 uses the analytic even/odd pair; HeH+ uses an independent
Gram–Schmidt frame and brackets stationary angles of the direct expectation.
This only shares the already verified M2 integrals, not a Fock build,
canonical orthogonalizer, or DIIS trajectory. The test values are identical
at 140 printed significant digits with 768- and 1024-bit integrals and
64 guard bits in the mpmath evaluation (mpmath 1.3.0). The executable test
also repeats binary64 HeH+ with both stopping thresholds divided by 64 and
checks the total against the same independent expectation.

```sh
nice -n 19 python3 tools/reference/scf-paired-oracle.py \
    build/pi-full-release/bin/mahoqc-integrals > apps/scf/tests/paired-oracle-values.json
nice -n 19 python3 tools/reference/scf-paired-oracle.py \
    build/pi-full-release/bin/mahoqc-integrals --bits 1024 > /tmp/paired-oracle-1024.json
cmp apps/scf/tests/paired-oracle-values.json /tmp/paired-oracle-1024.json
```

<a id="scf-05-calibration"></a>
### SCF-05 calibration of defaults

Measured 2026-12-11 with `pi-full-release` (GNU 15.2.0, Release,
OpenBLAS ILP64 0.3.32, MPLAPACK 3.0.1 at `f1575f6`, MPFR 4.2.2,
CODATA2022, one linear-algebra thread). Both optional types were enabled.
The base revision was `b571bce` with the uncommitted part A implementation.
The driver uses the shared geometries and spherical functions. It writes a
separate input/output archive per case and type, executes one process at a
time, and leaves the thresholds and iteration cap at their defaults.
For a fresh Release build, first install OpenBLAS ILP64 and the pinned
MPLAPACK package as described under [external numerical dependencies](../design/architecture.md#external-numerical-dependencies).
Set `mplapack_prefix` to that install prefix (below, `$HOME/opt/mplapack`).
To match the recorded run, use the versions above on the discovery paths:

```sh
mplapack_prefix="$HOME/opt/mplapack"
CC=gcc CXX=g++ cmake -S . -B build/scf-calibration -G Ninja \
    -DCMAKE_BUILD_TYPE=Release -DBLA_VENDOR=OpenBLAS \
    -DMAHOQC_ENABLE_BINARY128=ON -DMAHOQC_ENABLE_MPFR=ON \
    -DMAHOQC_MPLAPACK_REVISION=f1575f6 -DCMAKE_PREFIX_PATH="$mplapack_prefix"
nice -n 19 cmake --build build/scf-calibration -j4
nice -n 19 python3 tools/reference/scf-calibration.py \
    build/scf-calibration/bin/mahoqc-scf "$(mktemp -d /tmp/mahoqc-scf-calibration.XXXXXX)"
```

Energy columns are signed, in hartree. Projector distance is the Frobenius
norm of the spin-summed density difference divided by two in the common
binary64 overlap metric; it tests the occupied branch without comparing MO
signs. It is not an energy-error criterion or a proof of a minimum.

| Case | Type | Rank | Iterations | Last change | Residual | Energy minus MPFR-512 | Projector distance |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| H2 STO-3G | binary32 | 2 | 2 | 2.384186E-7 | 3.530425E-7 | 7.480100E-9 | 1.778325E-7 |
| H2 STO-3G | binary64 | 2 | 2 | 0 | 5.011323E-17 | 1.396974E-15 | 8.850446E-16 |
| H2 STO-3G | binary128 | 2 | 2 | 0 | 4.814825E-35 | -1.517805E-35 | 2.436425E-34 |
| H2 STO-3G | mpfr-256 | 2 | 2 | 3.454467E-77 | 3.670372E-77 | -5.544075E-77 | 2.514984E-77 |
| H2 STO-3G | mpfr-512 | 2 | 2 | 0 | 0 | 0 | 0 |
| H2 6-31G | binary32 | 4 | 4 | 0 | 7.003546E-7 | -1.865503E-7 | 7.422503E-7 |
| H2 6-31G | binary64 | 4 | 5 | -1.949552E-13 | 8.037113E-12 | -6.503791E-16 | 4.871656E-12 |
| H2 6-31G | binary128 | 4 | 7 | -3.851860E-34 | 2.240097E-32 | -5.497972E-34 | 1.362372E-32 |
| H2 6-31G | mpfr-256 | 4 | 9 | 3.454467E-77 | 6.369174E-77 | 2.323281E-77 | 1.564857E-76 |
| H2 6-31G | mpfr-512 | 4 | 10 | 5.966673E-154 | 4.281031E-140 | 0 | 0 |
| H2 cc-pVDZ | binary32 | 10 | 5 | 4.768372E-7 | 6.780028E-7 | -4.064374E-7 | 9.306740E-7 |
| H2 cc-pVDZ | binary64 | 10 | 6 | -1.483258E-13 | 6.472933E-12 | 1.195433E-16 | 6.690252E-12 |
| H2 cc-pVDZ | binary128 | 10 | 9 | -1.540744E-33 | 9.868836E-33 | -4.180176E-34 | 4.283804E-33 |
| H2 cc-pVDZ | mpfr-256 | 10 | 11 | 8.636169E-77 | 3.584010E-76 | -1.681255E-77 | 2.322013E-76 |
| H2 cc-pVDZ | mpfr-512 | 10 | 12 | -1.044168E-153 | 1.462406E-119 | 0 | 0 |
| Water STO-3G | binary32 | 7 | 7 | 3.051758E-5 | 2.384186E-6 | 9.122851E-6 | 2.264692E-6 |
| Water STO-3G | binary64 | 7 | 9 | 4.263256E-14 | 9.282297E-13 | 3.490285E-14 | 6.352491E-13 |
| Water STO-3G | binary128 | 7 | 12 | -2.465190E-32 | 1.203706E-29 | 2.091690E-32 | 1.610282E-29 |
| Water STO-3G | mpfr-256 | 7 | 15 | 2.210859E-75 | 3.515139E-65 | -5.704449E-76 | 2.899288E-65 |
| Water STO-3G | mpfr-512 | 7 | 18 | 9.546676E-153 | 8.541436E-142 | 0 | 0 |
| Water 6-31G | binary32 | 13 | 9 | -3.051758E-5 | 3.600120E-5 | -1.972855E-5 | 6.381708E-5 |
| Water 6-31G | binary64 | 13 | 16 | -1.421085E-13 | 2.710276E-12 | -1.727224E-13 | 3.184540E-12 |
| Water 6-31G | binary128 | 13 | 30 | 0 | 3.782419E-26 | 1.145140E-31 | 8.128476E-26 |
| Water 6-31G | mpfr-256 | 13 | 65 | -4.421718E-75 | 2.901386E-58 | -2.368304E-75 | 4.823370E-58 |
| Water 6-31G | mpfr-512 | 13 | 128 | -5.728006E-152 | 2.387262E-115 | 0 | 0 |
| Water cc-pVDZ | binary32 | 24 | 10 | -2.288818E-5 | 4.541874E-5 | 1.364775E-5 | 2.408595E-5 |
| Water cc-pVDZ | binary64 | 24 | 17 | -8.526513E-14 | 1.704997E-12 | -8.784336E-15 | 3.898718E-12 |
| Water cc-pVDZ | binary128 | 24 | 33 | -9.860761E-32 | 1.462680E-25 | -2.265385E-31 | 2.814481E-25 |
| Water cc-pVDZ | mpfr-256 | 24 | 70 | 4.421718E-75 | 7.358029E-58 | 4.358993E-75 | 1.178659E-57 |
| Water cc-pVDZ | mpfr-512 | 24 | 138 | -1.050134E-151 | 4.828937E-116 | 0 | 0 |

All six binary32 runs converged in 2–10 iterations with matching rank,
occupations, and close projectors. The largest relative binary32–binary64
energy difference was `3.601e-7` (H2/cc-pVDZ); all are below the
`3.052e-5` empirical budget. Water/6-31G and water/cc-pVDZ used about 70%
and 89% of the binary32 residual threshold, respectively, so convergence
margin is not uniform even within this set.

At the former cap of 100, MPFR-512 water/6-31G and water/cc-pVDZ met the
energy-change gate but not the residual gate (residuals `6.030775E-90` and
`5.408395E-83` hartree, respectively). The owner decision of 2026-12-11
raised the default cap to 200 for every scalar type, leaving the convergence
thresholds and the eight-vector DIIS subspace unchanged. The two MPFR-512
water cases now converge within the default in 128 and 138 iterations,
respectively, matching their earlier cap-250 retries.

<a id="near-cutoff-two-ao-model"></a>
#### Near-cutoff two-AO model

The typed test uses a unit-diagonal overlap with off-diagonal $1-\delta$,
where $\delta=128e$, zero ERIs, and a core Hamiltonian with zero diagonal
and unit off-diagonal. The odd occupied orbital has exact projected Fock
value $-1/\delta$ and AO density entry $P_{00}=1/\delta$. Both are powers
of two up to sign. The test checks the adjacent representable neighbors
of a separate exact spectral gate, so that solver roundoff does not move a
gate input. The near-cutoff errors below are measured against the analytic
values, not against another eigensolve. Relative errors are signed and use
the magnitude of the exact value as denominator.

| Type | Relative projected Fock error | Relative density error | Occupied metric defect | Retained rank (default cutoff) |
| --- | ---: | ---: | ---: | ---: |
| binary32 | 5.96046E-8 | -5.96046E-8 | -5.96046E-8 | 2 |
| binary64 | 2.22045E-16 | -2.22045E-16 | -2.22045E-16 | 2 |
| binary128 | -3.85186E-34 | 3.85186E-34 | 3.85186E-34 | 2 |
| mpfr-256 | — | — | metric guard refused | — |
| mpfr-512 | — | — | metric guard refused | — |

Recorded 2026-12-11 using `nice -n 19 build/pi-full/modules/scf/test_scf`
(and `512` as the argument for the second MPFR context). With cutoff raised
above the odd eigenvalue the rank is one for every type, the even orbital is
occupied, and the retained-space energy is $2/(2-\delta)$, a separate
stationary solution. Its evaluation differs from the rounded analytic
value by at most two spacings at that value in every type; both accepted
iterations give the same energy. The exact change from dropping the odd
mode is $2/(2-\delta)+2/\delta$, not an error from stopping the iterations.
MPFR metric-guard refusals at the default cutoff are kept as numerical
failures; the tests do not relax or repair the metric.

<a id="implementation-record-part-b"></a>
## Implementation record (M3 part B)

- **Source fidelity:** Part B implements the committed [source notes](../notes/scf/m3-scf-notes.md#sources-consulted),
  [independent spin variations](../derivations/scf/hartree-fock.md#uhf-independent-variations),
  [UHF formulation](../formulation/scf/hartree-fock.md#uhf-eq-001), and [design](../design/scf.md).
  No new literature fidelity review was performed. The work was AI-assisted;
  no other quantum chemistry implementation, source, library, or black-box
  results were used.
- **Mathematical checks:** [`verify_uhf.py`](../../tools/symbolic/verify_uhf.py)
  checks the opposite-spin pair expansion and independent variations in a
  nonidentity metric using exact algebra. It applies spin raising through the
  signed occupation determinants of a three-orbital frame, including nested,
  orthogonal, partly overlapping, and empty beta spaces.
- **Implementation checks:** The [typed tests](../../modules/scf/tests/test_scf.cpp)
  check the symmetric two-site branch against both RHF and the lower-energy
  separated trial determinant. On the paired branch the typed check compares
  total, one-electron and two-electron energies and both half densities. They exercise joint DIIS with opposite spin
  errors and with non-proportional combined errors. The latter have old-pair
  weight $1/5$, rather than $2$ (alpha only) or $0$ (beta only); the Fock
  markers check the shared coefficients in both spin blocks. The tests also
  cover beta metric rejection, rank and count rejection, and the exact
  one-electron spin. The
  [executable tests](../../apps/scf/tests/test_mahoqc_scf.py) reconstruct the
  spin projectors and the occupied-pair expectation, check physical in-class
  energies and bound the off-class Fock elements, and compare the total
  energy and spin to the independent oracle in all enabled encodings. A
  binary64 linear H3 doublet uses M2 overlap and reflection parity to
  reconstruct the fixed canonical frame analytically. From the core and
  first plain determinants it minimizes the two-spin affine objective in
  one variable independently of the bordered solve, then checks the physical
  energy and residual of the outgoing DIIS determinant. Either single-spin
  fit gives a distinguishable energy. Test-only stopping gates accept that
  determinant at iteration three. Rebuilding both physical Focks from the
  accepted density side-cars and projecting the AO-metric commutators checks
  the reported maximum directly ([`SCF-EQ-004`](../formulation/scf/hartree-fock.md#scf-eq-004),
  [`SCF-EQ-005`](../formulation/scf/hartree-fock.md#scf-eq-005)). Both spin
  residuals are well above the rounding budget and beta supplies the maximum.
  Binary64 OH is
  also tested at both stopping thresholds divided by 64. File and record
  restart tests check both archived coefficient blocks, replay without the
  source archive, reject conversion from RHF, and exercise corrupt or missing
  beta payloads and mismatched metadata. The `symbolic-uhf` and augmented SCF
  tests are registered under `M3;scf`; oracle regeneration and calibration are
  offline.

<a id="unrestricted-determinant-oracle"></a>
### Unrestricted determinant oracle

[`scf-uhf-oracle.py`](../../tools/reference/scf-uhf-oracle.py) is the open-shell
companion to the paired oracle. It shares M2 integral values but does not
build Focks, use a canonical overlap reduction, take orbitals from the
solver, or run SCF. It evaluates occupied spin pairs via
[`SCF-EQ-101`](../derivations/scf/hartree-fock.md#scf-eq-101), expanding the
expectation about a fixed determinant by one missing orbital for each spin
where needed. Independent normalization of the two trial hole vectors
rotates the occupied spaces. A Cholesky metric factor and a core eigensystem
initialize the chart. The search uses descent from three starting rotations
and refines the roots of central-difference derivatives. It checks positive
curvature in the chart and agreement among these local searches. A separate
three-orbital model varies the alpha hole and beta particle independently;
zero ERIs give a known lowest core filling and an added on-site term checks
that branch's pair energy.

H (atom) has no variational freedom at this basis size. Li optimizes the
beta orbital in the radial block. For OH (O at the origin, H at 1.85 bohr
along positive z), the compared branch has both transverse functions in
alpha and one in beta; the oracle fixes the azimuth and searches the sigma
spaces. This is a symmetry-sector reference, not a proof of a global UHF
minimum. Its spin expectation uses the squared projection of the beta
space onto the alpha hole, as in the [spin-raising derivation](../derivations/scf/hartree-fock.md#total-spin-of-a-collinear-determinant).
All three use neutral doublets and spherical STO-3G. The executable comparisons
use the empirical 256-spacing relative energy budget for these cases, with
a floor of `1e-132` for reference serialization. The spin comparison includes
16 times the gradient threshold to allow first-order rotation error; this
is an empirical budget, not a guaranteed conversion of residual into error.

```sh
nice -n 19 python3 tools/reference/scf-uhf-oracle.py \
    build/pi-full-release/bin/mahoqc-integrals > apps/scf/tests/uhf-oracle-values.json
nice -n 19 python3 tools/reference/scf-uhf-oracle.py \
    build/pi-full-release/bin/mahoqc-integrals --bits 1024 > /tmp/uhf-oracle-1024.json
cmp apps/scf/tests/uhf-oracle-values.json /tmp/uhf-oracle-1024.json
```

The values agree at 135 significant digits with 768- and 1024-bit integrals
and 64 guard bits in mpmath 1.3.0. Increasing integral precision also decreases
the finite-difference step.

<a id="part-b-default-calibration"></a>
### Part B default calibration

Measured on 2026-12-11 at `a31f778` plus part B, with the same GNU Release
configuration, one thread, and dependencies as [part A](#scf-05-calibration).
Run the same driver with `--method uhf` and a fresh archive directory:

```sh
nice -n 19 python3 tools/reference/scf-calibration.py \
    build/pi-full-release/bin/mahoqc-scf "$(mktemp -d /tmp/mahoqc-uhf-calibration.XXXXXX)" --method uhf
```

The projector distance now takes the larger of the two spin distances, with
unit occupation. For OH the raw distance records the different degenerate
transverse beta lines selected in the unperturbed runs. The last column
aligns each line to a common azimuth by rotating both spin projectors by
that same physical rotation in the transverse O pair; no density entries
are dropped. The aligned norms support branch equivalence up to azimuth,
not identical determinants in fixed AO coordinates. The energy columns
are signed and in hartree.

| Case | Type | Rank | Iterations | Last change | Residual | Energy minus MPFR-512 | Projector distance | OH azimuth-aligned distance |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| H STO-3G | binary32 | 1 | 2 | 0 | 0 | -2.096215E-7 | 2.384186E-7 | — |
| H STO-3G | binary64 | 1 | 2 | 0 | 0 | -1.832035E-17 | 4.440892E-16 | — |
| H STO-3G | binary128 | 1 | 2 | 0 | 0 | -8.752720E-35 | 7.703720E-34 | — |
| H STO-3G | mpfr-256 | 1 | 2 | 0 | 0 | -1.377712E-77 | 0 | — |
| H STO-3G | mpfr-512 | 1 | 2 | 0 | 0 | 0 | 0 | — |
| Li STO-3G | binary32 | 5 | 4 | 9.536743E-7 | 2.384186E-7 | 1.005555E-6 | 2.152396E-7 | — |
| Li STO-3G | binary64 | 5 | 4 | 0 | 4.440892E-16 | 3.393912E-16 | 5.953111E-16 | — |
| Li STO-3G | binary128 | 5 | 4 | 0 | 3.851860E-34 | 4.060321E-33 | 4.865368E-34 | — |
| Li STO-3G | mpfr-256 | 5 | 4 | 0 | 0 | 4.940757E-77 | 6.088657E-77 | — |
| Li STO-3G | mpfr-512 | 5 | 4 | -2.386669E-153 | 1.491668E-154 | 0 | 0 | — |
| OH STO-3G | binary32 | 6 | 7 | -1.525879E-5 | 5.066395E-5 | 1.168859E-5 | 1.369279E+0 | 1.487348E-4 |
| OH STO-3G | binary64 | 6 | 10 | 2.842171E-14 | 4.914957E-12 | -2.444130E-14 | 8.903142E-1 | 1.013896E-11 |
| OH STO-3G | binary128 | 6 | 14 | -4.930381E-32 | 9.961122E-27 | -1.736384E-32 | 8.732583E-1 | 2.683580E-26 |
| OH STO-3G | mpfr-256 | 6 | 18 | -1.105430E-75 | 1.149336E-63 | 1.172410E-75 | 1.246547E+0 | 4.624021E-63 |
| OH STO-3G | mpfr-512 | 6 | 21 | 1.909335E-152 | 1.188500E-126 | 0 | 0 | 0 |

All runs converged, with the largest binary32–binary64 relative energy
error about `4.49e-7` (H). Binary32 OH used about 99% of its residual threshold;
this is a narrow margin on this host, not a guarantee across back ends.
No defaults were changed.

<a id="implementation-record-part-c"></a>
## Implementation record (M3 part C)

- **Source fidelity:** The AI-assisted implementation uses the existing
  [source notes](../notes/scf/m3-scf-notes.md#sources-consulted),
  [coupling derivation](../derivations/scf/hartree-fock.md#rohf-high-spin-determinant-and-the-single-coupling-operator),
  [formulation](../formulation/scf/hartree-fock.md#roh-eq-002), and
  [iteration design](../design/scf.md#iteration-and-final-orbitals), including
  the owner's aufbau decision. No other quantum chemistry implementation,
  library or black-box results were consulted, and no new literature review
  was performed.
- **Mathematics:** The [exact check](../../tools/symbolic/verify_rohf.py)
  compares every block of the exchange coupling assembled from orbital
  projectors with the density expression, tests the paired limit and the
  retained commutator identity in a nonidentity metric, and differentiates
  the direct spin-pair expectation in each of the three interclass planes.
- **Implementation:** The [typed checks](../../modules/scf/tests/test_scf.cpp)
  cover the paired limit, separated levels with a known minimum, exact spin,
  jointly validated closed/open restart columns, and both explicitly supplied
  bases of the cross-class degeneracy. A private trial-eigensolve seam keeps
  the aligned eigenbasis independent of backend tie-breaking; the production
  final reporting path must return the analytic $(0,0,3)$ block spectrum and
  the aligned spin projectors. The [executable checks](../../apps/scf/tests/test_mahoqc_scf.py)
  reconstruct the direct expectation, the spin projectors and the Roothaan
  spectrum and interclass residuals. For OH they also rotate the orbitals
  and estimate all three interclass derivatives by centered differences, and
  test a nontrivial closed-class rotation. For Li and OH in every enabled
  encoding, the executable checks also evaluate the UHF AO energy functional
  at the returned ROHF determinant (alpha fills closed and open columns;
  beta fills closed only). They compare energy components and total without
  reoptimizing the orbitals. Restart tests archive and replay
  the spatial side-car, and reject incompatible context and corrupted bytes.

The [mpmath oracle](../../tools/reference/scf-uhf-oracle.py) evaluates
[`SCF-EQ-101`](../derivations/scf/hartree-fock.md#scf-eq-101) independently
of the production Fock and DIIS. For OH it searches a symmetry branch with
one missing sigma orbital shared by the two spins, and a fixed occupied beta
pi line. H and Li are already nested in their respective symmetry branches.
The three-orbital sanity check rotates the shared frame directly from several
initial points, with and without on-site repulsion. Use the same 256-spacing
relative total-energy budget and reference serialization floor as in part B.
The independent [ROHF fixtures](../../apps/scf/tests/rohf-oracle-values.json)
are generated with `--method rohf`. The fixtures agree at all 135 printed
significant digits with 768- and 1024-bit integrals and 64 mpmath guard bits;
the higher precision run also reduces the finite-difference step. The
independent UHF OH branch is lower than the corresponding ROHF branch by
about `0.00112115` hartree (this comparison does not claim global minima).
For H and Li the independent UHF and ROHF energies agree.

<a id="part-c-default-calibration"></a>
### Part C default calibration

Measured on 2026-12-11 at `13e7596` plus part C, with the GNU Release full
build, OpenBLAS ILP64 and MPLAPACK `f1575f6`, one thread, and CODATA 2022
constants. All are neutral doublets, spherical STO-3G,
with OH at 1.85 bohr. Energies and residuals are in hartree; projector
distances have the same interpretation and OH azimuth alignment as in part B.
The MPFR-512 comparator here is a production run, not the independent oracle.

```sh
nice -n 19 python3 tools/reference/scf-calibration.py \
    build/pi-full-release/bin/mahoqc-scf "$(mktemp -d /tmp/mahoqc-rohf-calibration.XXXXXX)" --method rohf
```

| Case | Type | Rank | Iterations | Last change | Residual | Energy minus MPFR-512 | Projector distance | OH azimuth-aligned distance |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| H STO-3G | binary32 | 1 | 2 | 0 | 0 | -2.096215E-7 | 2.384186E-7 | — |
| H STO-3G | binary64 | 1 | 2 | 0 | 0 | -1.832035E-17 | 4.440892E-16 | — |
| H STO-3G | binary128 | 1 | 2 | 0 | 0 | -8.752720E-35 | 7.703720E-34 | — |
| H STO-3G | mpfr-256 | 1 | 2 | 0 | 0 | -1.377712E-77 | 0 | — |
| H STO-3G | mpfr-512 | 1 | 2 | 0 | 0 | 0 | 0 | — |
| Li STO-3G | binary32 | 5 | 4 | -9.536743E-7 | 8.978998E-8 | 5.555428E-9 | 4.683716E-7 | — |
| Li STO-3G | binary64 | 5 | 5 | 2.664535E-15 | 3.375078E-14 | 3.393912E-16 | 2.296999E-14 | — |
| Li STO-3G | binary128 | 5 | 7 | -1.540744E-33 | 1.648051E-34 | 2.520321E-33 | 7.350727E-34 | — |
| Li STO-3G | mpfr-256 | 5 | 8 | -2.763574E-76 | 3.822721E-62 | 1.874076E-76 | 2.610586E-62 | — |
| Li STO-3G | mpfr-512 | 5 | 10 | 5.966673E-154 | 9.706428E-155 | 0 | 0 | — |
| OH STO-3G | binary32 | 6 | 5 | -7.629394E-6 | 4.053116E-6 | 1.553885E-5 | 1.369276E+0 | 1.580940E-6 |
| OH STO-3G | binary64 | 6 | 7 | -2.842171E-14 | 6.701306E-13 | -7.383076E-14 | 8.903142E-1 | 5.395908E-13 |
| OH STO-3G | binary128 | 6 | 10 | -2.465190E-32 | 6.162976E-33 | -8.148996E-33 | 8.732583E-1 | 5.624595E-33 |
| OH STO-3G | mpfr-256 | 6 | 12 | -5.527148E-75 | 1.090900E-60 | -2.032784E-75 | 1.246547E+0 | 1.008146E-60 |
| OH STO-3G | mpfr-512 | 6 | 15 | -9.546676E-153 | 2.240486E-150 | 0 | 0 | 0 |

All runs converged. The largest binary32–binary64 relative energy difference
was about `4.49e-7` (H). The binary32 OH residual used about 7.9% of the
existing limit, versus about 99% for UHF OH in part B. The aligned OH
spin projectors support the same physical branch up to azimuth. These
measurements do not guarantee convergence on other systems or back ends.
No defaults were changed.

<a id="implementation-record-part-d"></a>
## Implementation record (M3 part D)

Part D adds [regressions](../../regressions/M000003/README.md),
[samples](../../samples/M000003/README.md), and
[CI requirements](../../.github/workflows/ci.yml). It does not change the
SCF equations, solver, defaults or independent analytic and numerical
oracles of parts A–C. The work was AI-assisted using MahoQC's committed
formulation, design and verification plan. The external software was used
only as a black box through its documented user interface. No competing QC
source, internals or source-derived implementation was consulted.

- **Self references.** `update-reference` used a clean-source GCC 15.2.0
  Release build of `ee8e64e833fb0b60bcc80e2a7a865c6e2dca1d75`, OpenBLAS ILP64,
  MPLAPACK `f1575f6`, CODATA 2022, and one thread. There are 40 success
  archives (binary32, binary64, binary128 and MPFR-256 for each successful
  case); six negative cases use expected errors for the same four types.
  MPFR-512 remains covered by the separate executable and typed precision
  tests. The harness checks SCF's [threshold echo](../design/regression-harness.md#self-reference).
  The regression files occupy less than 0.9 MB of payload; the largest case
  (water/cc-pVDZ) occupies about 250 kB. No reference stores ERIs. Complete
  archives include their original metadata, history and MO arrays, but the
  regression comparisons ignore history and MO coefficients and energies.
- **Budgets.** Total energy uses about 256 spacings at one relative to the
  reported energy, consistent with the calibration in A–C. Nuclear
  repulsion uses 32 spacings relative (including XYZ conversion); Li's
  reference is zero. One- and two-electron components, AO densities and
  spin are first-order-sensitive to orbital changes. Their empirical
  absolute margins use about 64, 16 and 16 times the numerical value of the
  default gradient gate in hartree, respectively. These are change-detector
  margins, not a residual-to-error theorem. The two OH cases use the harness's
  [OH azimuth alignment](../design/regression-harness.md#oh-azimuth-alignment):
  a single spatial rotation inferred from the occupied beta transverse line
  is applied to total, alpha and beta. All entries then use the ordinary
  type-dependent density margin. The rotation preserves occupation; halving
  the transverse beta block cannot be explained by a different azimuth.
  The [harness tests](../../tests/test_regression_tools.py) exercise both
  a valid rotation and loss of occupation. Counts and ranks are exact.
- **Geometry and basis.** The shared H2/water files are unchanged. In the
  constructed OH file, H lies at `0.9789778395064` angstrom on positive z
  (`1.85` bohr times `0.529177210544` angstrom per bohr); Li lies at the
  origin. Both have constructed provenance. The active STO-3G v1 digest
  in the build data and the output matches the pinned BSE checksum
  `6e9edeb7ae5ee1c4155dbc84b8bad9b74f07077f8136c7531f86d7f0d358b638`.
  Li has the contracted three-primitive core s shell and two valence
  contractions (s and p) from the combined three-primitive entry. The
  [reader convention](../design/basis.md#source-and-format) is normalized
  primitive coefficients followed by contraction normalization. The
  external overlap and kinetic energy checks below verify that convention
  for the active basis, not a reimport or a library basis by name.

<a id="cross-type-comparison"></a>
### Cross-type comparison

```sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 python3 tools/reference/check-scf-cross-type.py build/pi-full-release/bin
```

The [offline tool](../../tools/reference/check-scf-cross-type.py) uses NumPy
for the symmetric square root of the binary64 M2 overlap. It compares each
unit-occupation projector in this common metric; RHF uses half its total
AO density in each spin. On OH a shared spatial rotation per run aligns the
occupied beta transverse line to a common axis before both spin blocks are
compared. Counts and retained ranks must match. A maximum projector
Frobenius distance of `1e-3` discriminates branches: this empirical margin
is above the measured binary32 stopping drift in parts A–C and far below the
`sqrt(2)` distance for replacing an occupied line by an orthogonal one.
Only a matched branch is judged against the `256 * 2^-23` relative energy
budget. Residuals and differences below are in hartree. The B/C calibration
uses an inline OH distance of 1.85 bohr. Part D instead reads the angstrom
XYZ above and converts it in the working type. The OH rows are different
input paths, not repeated measurements on identical rounded coordinates.

| Case | Rank 32/64 | Alpha/beta (both) | Iterations 32/64 | Residual 32/64 | Max projector distance | E32 − E64 | Relative error |
| --- | --- | --- | --- | --- | ---: | ---: | ---: |
| `scf-rhf-h2-631g` | 4/4 | 1/1 | 4/5 | 7.004e-7 / 8.037e-12 | 7.422e-7 | -1.865503e-7 | 1.656e-7 |
| `scf-rhf-h2-ccpvdz` | 10/10 | 1/1 | 5/6 | 6.780e-7 / 6.473e-12 | 9.307e-7 | -4.064374e-7 | 3.601e-7 |
| `scf-rhf-h2-sto3g` | 2/2 | 1/1 | 2/2 | 3.530e-7 / 5.011e-17 | 1.778e-7 | +7.480098e-9 | 6.698e-9 |
| `scf-rhf-water-631g` | 13/13 | 5/5 | 9/16 | 3.600e-5 / 2.710e-12 | 6.382e-5 | -1.972855e-5 | 2.596e-7 |
| `scf-rhf-water-ccpvdz` | 24/24 | 5/5 | 10/17 | 4.542e-5 / 1.705e-12 | 2.409e-5 | +1.364775e-5 | 1.795e-7 |
| `scf-rhf-water-sto3g` | 7/7 | 5/5 | 7/9 | 2.384e-6 / 9.282e-13 | 2.265e-6 | +9.122851e-6 | 1.217e-7 |
| `scf-rohf-li-sto3g` | 5/5 | 2/1 | 4/5 | 8.979e-8 / 3.375e-14 | 4.684e-7 | +5.555428e-9 | 7.594e-10 |
| `scf-rohf-oh-sto3g` | 6/6 | 5/4 | 5/7 | 5.722e-6 / 7.088e-13 | 2.864e-6 | +3.553885e-5 | 4.779e-7 |
| `scf-uhf-li-sto3g` | 5/5 | 2/1 | 4/4 | 2.384e-7 / 4.441e-16 | 2.152e-7 | +1.005555e-6 | 1.375e-7 |
| `scf-uhf-oh-sto3g` | 6/6 | 5/4 | 8/10 | 3.338e-6 / 4.911e-12 | 2.361e-6 | +2.668859e-5 | 3.589e-7 |

All ten cases converged with matching branches and passed the energy budget.

<a id="black-box-comparison"></a>
### Black-box comparison: PySCF 2.15.1 (2026-12-11)

The owner extended the [M2 decision](integrals.md#black-box-comparison) to
M3. Run [the standalone comparison](../../tools/blackbox/compare-scf.py)
with the separate PySCF environment (Python 3.14.4 and NumPy 2.5.5 here):

```sh
nice -n 19 <pyscf-venv>/bin/python -I tools/blackbox/compare-scf.py build/pi-full-release/bin
```

- **Inputs.** MahoQC used the binary64 build and the neutral singlet and
  doublet cases above, with its usual SCF convergence thresholds. PySCF
  received the same XYZ geometries converted to bohr with MahoQC's CODATA
  factor. In bohr, H2 has its nuclei on z at `±0.6991986665858795`;
  water has O at the origin and H at `(±1.434419292583813, 0,
  1.110646846253655)`. OH and Li are as specified above. Spin, charge,
  rank and spin counts were checked; the rank and counts are in the
  cross-type table. All runs use spherical functions and no spatial symmetry.
- **Basis witness.** The tool reused the M2 shell expansion, digest checks
  and signed AO map. It supplied the same BSE v1 decimal exponents and
  coefficients as explicit per-atom shells through the documented NWChem
  parser, not PySCF's basis library. Calibration with a symmetry-free
  geometry matched s, p and d orders to the documented ones, with all
  phases positive. Every case then matched its own mapped AO overlap and
  kinetic matrices within the M2 identification gate (`1e-10` of each
  matrix's largest entry). Maximum absolute discrepancies were `6.66e-16`
  in overlap and `1.07e-14` hartree in kinetic energy.
- **SCF witness.** The PySCF [SCF user guide](https://pyscf.org/user/scf.html)
  and [generated SCF API reference](https://pyscf.org/pyscf_api_docs/pyscf.scf.html)
  were consulted for documented interfaces only, without following source
  links. PySCF ran ordinary RHF, UHF or ROHF, one thread,
  no density fitting, with a one-electron guess and cap of 200. The first
  energy/gradient targets were `1e-12`/`1e-7`, then `1e-14`/`1e-9`
  starting from the first density; both runs converged in every case.
  The table reports the change from tightening. Mapped spin projectors
  agree in the common M2 metric (`1e-7` empirical branch limit, with the
  same OH azimuth alignment). Compare only the total energies (`1e-8`
  hartree) and UHF spin diagnostic (`1e-8` absolute, allowing rotation
  error). No orbital energies, including ROHF's, were compared.

| Case | MahoQC E | PySCF E | MahoQC − PySCF | PySCF tightening | Max projector distance | Result |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| `scf-rhf-h2-631g` | -1.126755313449693 | -1.126755313449659 | -3.42e-14 | 0 | 3.63e-12 | agree |
| `scf-rhf-h2-ccpvdz` | -1.128700093562571 | -1.128700093562577 | +6.66e-15 | 2.22e-15 | 2.19e-11 | agree |
| `scf-rhf-h2-sto3g` | -1.116759307480098 | -1.116759307480081 | -1.73e-14 | 0 | 9.56e-16 | agree |
| `scf-rhf-water-631g` | -75.983940271452283 | -75.983940271452227 | -5.68e-14 | 2.84e-14 | 1.08e-10 | agree |
| `scf-rhf-water-ccpvdz` | -76.026653647750365 | -76.026653647750706 | +3.41e-13 | 2.27e-13 | 4.51e-10 | agree |
| `scf-rhf-water-sto3g` | -74.963319122851459 | -74.963319122851274 | -1.85e-13 | 0 | 4.03e-11 | agree |
| `scf-rohf-li-sto3g` | -7.315526005555428 | -7.315526005555429 | +8.88e-16 | 8.88e-16 | 8.25e-12 | agree |
| `scf-rohf-oh-sto3g` | -74.362385538847633 | -74.362385538847803 | +1.71e-13 | 4.26e-14 | 5.95e-13 | agree |
| `scf-uhf-li-sto3g` | -7.315526005555428 | -7.315526005555427 | -8.88e-16 | 0 | 7.48e-16 | agree |
| `scf-uhf-oh-sto3g` | -74.363506688593901 | -74.363506688594057 | +1.56e-13 | 2.84e-14 | 2.64e-10 | agree |

| UHF case | MahoQC spin squared | PySCF spin squared | MahoQC − PySCF | Result |
| --- | ---: | ---: | ---: | --- |
| Li | 0.75000000000000 | 0.75000000000000 | -2.22e-16 | agree |
| OH | 0.75345431123643 | 0.75345431120209 | +3.43e-11 | agree |

Energies and energy differences are in hartree; differences use values
before display rounding. These are separate binary64 validation records,
not harness `external-reference.json` files: the harness uses one external
record for every successful scalar type and rejects numbers too coarsely
reported for the wider self-reference budgets. The agreement is not a
source-fidelity check or a proof of stationarity, uniqueness or minimum
finding.

<a id="speed-labels"></a>
### Speed labels

Measured on 2026-12-11 with GCC 15.2.0 Release, binary128 and MPFR both on,
Intel Core i5-9600, one-minute load 2.97–3.72. Each entry is the largest of
three user-plus-system CPU times in seconds of the CTest command and its
children (`nice -n 19`, `ctest -R` one exact test at a time, `-j1`). The only
slow case is RHF water/cc-pVDZ; no maximum lies in the owner decision band.

| Case | binary32 | binary64 | binary128 | MPFR-256 | Label |
| --- | ---: | ---: | ---: | ---: | --- |
| `scf-rhf-h2-631g` | 0.09 | 0.11 | 0.11 | 0.13 | fast |
| `scf-rhf-h2-ccpvdz` | 0.10 | 0.11 | 0.14 | 0.31 | fast |
| `scf-rhf-h2-doublet` | 0.09 | 0.09 | 0.09 | 0.08 | fast |
| `scf-rhf-h2-iteration-cap` | 0.09 | 0.09 | 0.21 | 0.39 | fast |
| `scf-rhf-h2-sto3g` | 0.12 | 0.10 | 0.10 | 0.11 | fast |
| `scf-rhf-water-631g` | 0.12 | 0.15 | 0.55 | 2.66 | fast |
| `scf-rhf-water-ccpvdz` | 0.33 | 0.40 | 3.81 | 17.83 | slow |
| `scf-rhf-water-sto3g` | 0.10 | 0.11 | 0.20 | 0.53 | fast |
| `scf-rohf-h2-doublet` | 0.09 | 0.08 | 0.08 | 0.08 | fast |
| `scf-rohf-li-singlet` | 0.08 | 0.09 | 0.08 | 0.08 | fast |
| `scf-rohf-li-sto3g` | 0.09 | 0.10 | 0.12 | 0.16 | fast |
| `scf-rohf-oh-sto3g` | 0.17 | 0.13 | 0.22 | 0.34 | fast |
| `scf-uhf-h2-doublet` | 0.10 | 0.09 | 0.10 | 0.09 | fast |
| `scf-uhf-li-singlet` | 0.08 | 0.09 | 0.08 | 0.08 | fast |
| `scf-uhf-li-sto3g` | 0.09 | 0.11 | 0.11 | 0.15 | fast |
| `scf-uhf-oh-sto3g` | 0.10 | 0.12 | 0.15 | 0.31 | fast |

The full GCC Debug + ASan/UBSan CTest run completed the slow MPFR-256 case in
238.61 s wall time on this host; it was not a timeout. On 2026-12-11 the
owner approved retaining `regression:scf-rhf-water-ccpvdz:mpfr-256` in the
default suite as an exception to the approximate 30 s
[default-suite target](README.md#test-run-time), preserving four-type CI
coverage. The case remains labelled `slow` (17.8 s Release CPU time).

<a id="metric-step"></a>
## Metric step: plan and acceptance list (2026-12-26)

Plan for the step between M9 and M10, written before the code. The code exists since 2026-12-26: [results](#metric-results). The records of M3 above stay unchanged: they
describe the programs as they were. This section holds what
concerns the whole step; the parts of the modules are in
[`linalg`](linalg.md#metric-step), [`symmetry`](symmetry.md#metric-step),
[MP2](mp2.md#metric-step), [CI](ci.md#metric-step) and [CC](cc.md#metric-step).
[Design](../design/linear-algebra.md#metric-orthonormality).

### Three questions

1. **Source fidelity.** An AI reader compared the derivation with four sources
   ([notes](../notes/scf/m3-scf-notes.md#metric-comparison)); no human has. One misprint was found, without effect.
2. **Mathematical correctness.** All statements are proved in the text. `symbolic-metric`
   ([`verify_metric.py`](../../tools/symbolic/verify_metric.py)) repeats part of this:

   | Equations | What the program does |
   | --- | --- |
   | [`SCF-EQ-006`](../formulation/scf/hartree-fock.md#scf-eq-006), [`SCF-EQ-105`](../derivations/scf/hartree-fock.md#scf-eq-105) | Proves them for any order |
   | [`SCF-EQ-103`](../derivations/scf/hartree-fock.md#scf-eq-103), [`SCF-EQ-104`](../derivations/scf/hartree-fock.md#scf-eq-104), [`SCF-EQ-107`](../derivations/scf/hartree-fock.md#scf-eq-107), first form of [`SCF-EQ-108`](../derivations/scf/hartree-fock.md#scf-eq-108), [`SYM-EQ-111`](../derivations/symmetry/point-groups.md#sym-eq-111), [`SYM-EQ-113`](../derivations/symmetry/point-groups.md#sym-eq-113) | Proves them for the small orders it names |
   | Identity of [`SYM-EQ-114`](../derivations/symmetry/point-groups.md#sym-eq-114) | Checks one representation and one frame, with a general action |
   | [`SCF-EQ-106`](../derivations/scf/hartree-fock.md#scf-eq-106), [`SCF-EQ-109`](../derivations/scf/hartree-fock.md#scf-eq-109) to [`SCF-EQ-111`](../derivations/scf/hartree-fock.md#scf-eq-111), [`SCF-EQ-113`](../derivations/scf/hartree-fock.md#scf-eq-113) | Checks the bounds on examples in rational arithmetic |
   | [`SCF-EQ-112`](../derivations/scf/hartree-fock.md#scf-eq-112), [`SYM-EQ-112`](../derivations/symmetry/point-groups.md#sym-eq-112), inequality of [`SYM-EQ-114`](../derivations/symmetry/point-groups.md#sym-eq-114) | Nothing |
3. **Implementation correctness.** Planned below. The oracle of a rounding error is
   integer or rational arithmetic on the stored numbers, not a wider run of the same code.

### What is empirical

The factors 8 and 1 of the two limits have no proof. A trial program measured
corrected defects of at most 0.27 of $\tau_X$ for 17 molecules in up to four types. The repeated measurement will state
the largest ratio for each test. The beryllium atom of the [symmetry design](../design/symmetry.md#metric-step) is refused although nothing is wrong,
and correct vectors of the kind of the 256 constructed pairs of the
[derivation](../derivations/scf/hartree-fock.md#metric-verification) can be. This is recorded, not repaired by a wider limit.

<a id="metric-budgets"></a>
### Comparisons and their budgets

Chosen on 2026-12-26, before the code. A difference above its budget is a failure to be explained; the budget is not widened after it.

**What is compared.** Two runs with the same stored coordinates (with symmetry off those of the projected geometry), basis, rank $K_{\mathrm r}$, electrons, frozen
orbitals and thresholds, on the same SCF branch: for each spin the occupied projectors differ by at most $10^{-3}$ in the overlap
metric, the margin of the [comparison between types](#cross-type-comparison). On different branches the energies are not compared; the run is repeated from matched orbitals.
Rank, electron counts, frozen and active counts and exit status agree exactly.

**Symbols.** $E$ is the total and $E_{\mathrm c}$ the correlation energy; $\tau_E$, $\tau_g$ the thresholds `energy_change` and `orbital_gradient` of the runs; $\tau_r$ the residual
threshold of CCSD or CI, zero for MP2; $W=2(\sum_i\epsilon_i^2)^{1/2}$ for a closed shell, energies in hartree. The new molecules are all closed shells.

| Comparison | Budget in hartree | Kind and reason |
| --- | --- | --- |
| SCF energy; symmetry on, off, subgroup | $B_{\mathrm S}=2W\tau_X+256e\lvert E\rvert+2\tau_E$ | Metric: [`SCF-EQ-108`](../derivations/scf/hartree-fock.md#scf-eq-108) with an accepted defect in each run. Rounding of the sums: the empirical 256 spacings of [M3](#precision-per-type-proposed). Convergence: one threshold for each run |
| MP2, CCSD and triples energies; the same | $B_{\mathrm c}=16\max(\tau_g,\tau_r)+8\tau_X\lvert E_{\mathrm c}\rvert$ | Convergence: the empirical factor of [M9](cc.md#part-d-measurements), since correlation energies are of first order in the residual. Metric: four orbitals for each integral, two runs; estimate without small denominators |
| Total energies with correlation | $B_{\mathrm S}+B_{\mathrm c}$ | Sum |
| Full CI roots of four H; symmetry on, off | $B_{\mathrm I}=16\tau_r+B_{\mathrm S}$ | Independent of rotations of the orbitals, so convergence enters by the residual only; empirical |
| Four H, binary64 against binary128 | $32Ke\operatorname{cond}_{\mathrm r}\max(1,W)$ with the $e$ of binary64, plus the budget of the row above for binary64 | Rounded integrals, magnified by the frame ([`SCF-EQ-107`](../derivations/scf/hartree-fock.md#scf-eq-107)); the factor 32 is that of the arithmetic gates, empirical |
| Stored regression inputs, previous against new program | The tolerance of `comparison.json` of the case, unchanged | Existing rule |
| Samples, previous against new | $B_{\mathrm S}$, $B_{\mathrm c}$, $B_{\mathrm I}$, with the measured defect of the previous orbitals for $\tau_X$ if it is larger; open shells with the sum over spins of $(\sum_i(f^{\sigma}_{ii})^2)^{1/2}$ for $W$ | As above; the previous program does not correct $X$ with symmetry off |

Examples in binary64: $B_{\mathrm S}$ is about $5\cdot10^{-11}$ for butadiyne in 6-31G (estimated from the carbon cores), $B_{\mathrm c}$ about $2.3\cdot10^{-10}$. In binary32 the budgets are weak and
the wider types carry the evidence. The budgets find a wrong branch, a wrong space or a lost block. Small faults are the task of the planted ones below.

**Degenerate states and labels.** Roots are compared as sorted lists. Roots closer than twice the budget form a cluster, which is compared whole; a cluster cut by the
number of requested roots is left out, or more roots are requested. Labels with symmetry off belong to $C_1$ and are **not** compared with those of the full group: they are tested on their
own, by partner counts and by restriction to the subgroup of the run. Orbital energies, densities, natural occupations and leading coefficients are judged only where a regression case has a tolerance for them,
densities only for isolated roots; elsewhere the difference is reported.

<a id="metric-fixtures"></a>
### Fixtures with a known answer

All numbers are fixed in the test. Defects of vectors and faults are computed in rational arithmetic from the stored numbers and lie at least one part in thirty-two away from the limits they separate.

- **Weak orbital.** $S$ with unit diagonal and off-diagonal element $1-d$, $d=3\cdot2^{-17}$; column $(a,-a)$, $a$ the rounded $(2d)^{-1/2}$. Its exact defect is below $10^{-3}\tau_X$ in all four types.
  The ordinary product, written as a loop in index order with every operation rounded, measures 4.8, 4.8, 7.5 and 2.8 times $\tau_X$ in binary32, binary64, binary128 and MPFR(256)
  (computed in rational arithmetic on 2026-12-26). The test must accept the column, and this loop in place of the accurate product must be refused.
- **No demand on the BLAS.** What an ordinary library product does for a given molecule depends on its order of operations. It is reported for each platform and is no test.
- **Limits by hand.** $K=4$, $n=3$, spectrum $2^{-30},\tfrac1{64},1,\tfrac74$: $\operatorname{cond}_{\mathrm r}=112$, so that $a_n<e\operatorname{cond}_{\mathrm r}<a_K=\tau_X$, about $96e$, $112e$ and $128e$. A forbidden
  block of $104e$ relative to the operator is accepted and one of $120e$ refused. With $\tfrac1{32}$ for $\tfrac1{64}$ the value $56e$ is below $a_n$: $80e$ is accepted and $104e$ refused.
  For the commutators, whose present limit is $a_{2n}$: $K=8$, $n=3$, retained $\tfrac1{128},1,\tfrac{13}8$, the others $2^{-30}$, $\operatorname{cond}_{\mathrm r}=208$; $200e$ is accepted and $232e$ refused, between $a_6$, about $192e$, and $a_8$, about $256e$.
- **The same through `adapt`.** Four H atoms on a line, distances 0.5, 0.4 and 0.6 bohr, one $s$ function of exponent 0.52 bohr⁻² each, cutoff 0.005: one mode is dropped and $\operatorname{cond}_{\mathrm r}\approx112$.
  `Adaptation::invariance` equals $e\operatorname{cond}_{\mathrm r}$ of the returned spectrum bit for bit and is below $a_K$.

**Handover.** One mutation for each path sets the value to zero, another to $\max(\tau_X,e\operatorname{cond}_{\mathrm r})$; each must be found by a test of that path.

| Path | Code | Found by |
| --- | --- | --- |
| First adaptation of an SCF, all applications | `Spatial::adapt` in [`scf_symmetry.hpp`](../../apps/common/scf_symmetry.hpp) | `Blocking::invariance` equals `Adaptation::invariance`, fixture above |
| Descent to a subgroup | Second call of the same function | The same after a forced descent |
| Gradient and optimization | [`optimization_provider.cpp`](../../modules/scf_gradient/src/optimization_provider.cpp) | The same at a second geometry |
| MP2 | `projector` in [`slices.cpp`](../../modules/posthf/src/slices.cpp), which reads the adaptation | The two commutator faults |

### Planned tests of `scf`

- The returned $X$ equals, bit for bit, a separately corrected frame. Nothing is
  assumed about how much an eigensolver loses.
- The fixtures above. A planted defect on both sides of $\tau_X$; a forbidden block and a wrong operation on both
  sides of the invariance limit; zero, negative, infinite, NaN and 1/4 as `invariance`.
- Restart: a copy that leaves its species by more than the present limit, but less than the wider ones, is refused.
- Spectrum and cutoff that do not fit give no limit. Spectrum, rank, retained and dropped vectors are
  bit-identical to the previous program.

### Planned measurements

- All inputs of `regressions/` and `samples/`, previous against new program, every type, with the [budgets](#metric-budgets); cause and size of each change.
- The refused molecules of the [CC record](cc.md#reference-metric) with symmetry on, off and in a
  subgroup. Displaced geometries of acetylene.
- In binary32 with symmetry off the number of iterations of a single input can change in both directions. Report the
  distribution over equivalent inputs; change no convergence limit.
- Faults of growing size in $S$, $F$, an action and a coefficient: first size refused, and
  change of the energy before that ([symmetry](symmetry.md#metric-step)).
- Old restart files are read, and the limit $8\sqrt e$ of the guess is unchanged. Restart of the four H atoms at full rank in MPFR(256).

<a id="metric-configurations"></a>
### Configurations

GCC Debug with sanitizers and binary32 and binary64; the same with all four types; GCC Release with all four types; Clang Release with binary32 and binary64. Each runs the tests of
`linalg`, `scf`, `symmetry`, `scf_gradient`, `optimization`, `frequencies`, `posthf`, `ci`, `cc`, of the executables built on them, and `regression-tools-tests` for the harness. Energy comparisons and measurements run in GCC Release.

### Acceptance before the code

| Item | State |
| --- | --- |
| Required notation is defined | Yes: [metric notation](../formulation/notation.md#metric-notation) |
| Permitted references are identified | [Higham](../references/bibliography.md#higham-2002), [Ogita, Rump and Oishi](../references/bibliography.md#ogita-rump-oishi-2005), [Parlett](../references/bibliography.md#parlett-1998), [Björck and Bowie](../references/bibliography.md#bjorck-bowie-1971) |
| Working notes exist | [Notes](../notes/scf/m3-scf-notes.md#metric-step) |
| Nontrivial derivation exists | [Frame](../derivations/scf/hartree-fock.md#rounding-errors-of-the-retained-frame), [actions](../derivations/symmetry/point-groups.md#actions-in-a-stored-frame) |
| Normative formulation exists | [`SCF-EQ-006`](../formulation/scf/hartree-fock.md#scf-eq-006); [`SCF-EQ-002`](../formulation/scf/hartree-fock.md#scf-eq-002) and [`SYM-EQ-009`](../formulation/symmetry/point-groups.md#sym-eq-009) keep their meaning |
| Equations have stable IDs | Yes, in the [registry](../provenance/equation-id-registry.tsv) |
| Algorithmic choice is documented | [Design](../design/linear-algebra.md#metric-orthonormality) |
| Assumptions are explicit | [`SCF-AS-001`](../derivations/scf/hartree-fock.md#scf-as-001) to [`SCF-AS-005`](../derivations/scf/hartree-fock.md#scf-as-005), [`SYM-AS-001`](../derivations/symmetry/point-groups.md#sym-as-001) |
| Verification strategy is defined | This section with its [budgets](#metric-budgets) and [fixtures](#metric-fixtures), and those of the modules |
| Independent oracle is identified | Exact arithmetic on stored numbers; symmetry off against on; binary64 against wider types |
| Provenance is recorded | [Derivation map](../provenance/derivation-map.md#metric-step) |
| Review of the documents | By an AI agent, 2026-12-26; findings judged and applied by another. No human review |

<a id="metric-acceptance"></a>
### Acceptance of the step

Tests of the changed modules in every [configuration](#metric-configurations); mutations of the product, the correction, both limits, the handover and each widened test
found, or named as not found with the reason; manual pages and records in the commits of the code; the
[planned cases](../design/regression-harness.md#metric-step) with references from committed programs; stored
references kept if every comparison passes; the complete suites once at the end; acceptance by the owner.

<a id="metric-results"></a>
## Metric step: results (2026-12-26)

Record of part 2, the code, and of part 3, the [regression cases](#metric-cases); part 4 is the [closure run](#metric-closure). "Previous" are the programs of M9, "new" those of this step, both GCC 15.2 Release with all types, OpenBLAS 0.3.32 (ILP64) on a Zen processor,
MPLAPACK `f1575f6`. Limits and budgets are those of the [plan](#metric-step); none was changed after a measurement. The modules record their own part:
[`linalg`](linalg.md#metric-results), [`symmetry`](symmetry.md#metric-results), [MP2](mp2.md#metric-results), [CI](ci.md#metric-results), [CC](cc.md#metric-results).

<a id="metric-tests"></a>
### Tests

| Test | Shows |
| --- | --- |
| [`test_metric.cpp`](../../modules/linalg/tests/test_metric.cpp) | Product, correction, norm and both limits |
| [`weak_orbital.hpp`](../../modules/linalg/tests/weak_orbital.hpp) | The weak orbital and the written loop, one fixture for all modules |
| [`test_scf.cpp`](../../modules/scf/tests/test_scf.cpp) | $X$ is bit for bit the separately corrected frame; spectrum, retained and dropped vectors are those of the eigensolver; the correction stage alone, [`corrected_frame.hpp`](../../modules/scf/src/corrected_frame.hpp): a frame that needs the second step, one that two steps cannot repair; final test on both sides of $\tau_X$; forbidden block and commutator of 80 to 232 $e$ on both sides of each limit; invalid limits; a restart copy outside its species by 96 $e$ accepted and by 512 $e$ refused although the invariance limit is 1024 $e$; the coordinates of a weak restart orbital |
| [`test_species.cpp`](../../modules/symmetry/tests/test_species.cpp) | The [symmetry record](symmetry.md#metric-results) |
| [`test_scf_symmetry.cpp`](../../apps/common/tests/test_scf_symmetry.cpp) | Handover in the driver of all applications, first adaptation and after a forced descent |
| [`test_optimization_provider.cpp`](../../modules/scf_gradient/tests/test_optimization_provider.cpp) | Handover of gradient and optimization at two geometries, through [`blocked_frame.hpp`](../../modules/scf_gradient/src/blocked_frame.hpp), which the provider uses |

In MPFR(512), which the plan did not list, the written loop measures 2.9 times $\tau_X$ for the weak orbital.

Tests of the changed code and of the executables built on it, and `regression-tools-tests` (no whole suite, no regression test):

| Configuration | Tests passed |
| --- | ---: |
| Clang 21 Release, binary32 and binary64 | 170 of 170 |
| GCC Release, all types | 260 of 260 |
| GCC Debug with sanitizers, binary32 and binary64 | 170 of 170 |
| GCC Debug with sanitizers, all types | 260 of 260 |

No warning (warnings are errors). No new or extended module test takes more than 9 s with sanitizers under load. After the review its corrections were entered and all these tests repeated; the outputs of all programs, side-car files included, stayed bit for bit the same.

<a id="metric-previous"></a>
### Previous against new programs

All inputs that `regressions/` and `samples/` held before part 3, each in its own type and in every type with a stored reference: 317 pairs, compared member by member. No change of status: 290 succeed and 27 end in the intended error, before and after.
With the tolerances of `comparison.json`, all 252 pairs of successful regression runs and all 262 comparisons of a new output with a stored reference pass, so that **no reference is regenerated**.

| Largest change, hartree | binary32 | binary64 | binary128 | MPFR(256) |
| --- | ---: | ---: | ---: | ---: |
| SCF total energy | 6.0e-5 | 1.2e-13 | 1.2e-31 | 5.5e-75 |
| One- or two-electron energy alone | 9.6e-5 | 2.2e-12 | 6.8e-26 | 5.8e-57 |
| Orbital energies | 2.1e-4 | 4.5e-13 | 1.6e-26 | 1.3e-57 |
| MP2 correlation | – | 7.3e-15 | – | – |
| CCSD correlation; triples | 3.0e-8; 5.8e-8 | 8.3e-16; 2.3e-16 | 1.3e-36; 9.3e-39 | 3.7e-70; 1.6e-70 |
| CI roots | 2.6e-5 | 2.3e-13 | 2.5e-32 | 4.1e-66 |
| Gradient (hartree/bohr); wavenumbers (cm⁻¹) | – | 1.8e-13; 2.5e-8 | – | – |
| Natural occupations (no unit) | 8.6e-7 | 6.6e-14 | 1.5e-32 | 1.4e-65 |

- *Cause:* the orthonormal vectors are corrected with symmetry off, and with an accurate product with symmetry on. The one- and two-electron energies change more than the total, in which these changes cancel. The largest changes in the wide types occur at the **same** number of iterations: ammonia in binary128 (6.8e-26, 12 iterations before and after) and ROHF OH in MPFR (1.4e-59, 12 and 12). The rounding of the starting frame gives another numerical path to a point within the convergence threshold. Only for ammonia in MPFR (5.8e-57) does the run also stop one iteration earlier. The causes were not separated further.
- *Discrete changes:* the number of SCF iterations in three runs (binary32 10 to 9 and 10 to 7, MPFR 16 to 15); among printed leading determinants and amplitudes the order or choice of members of equal size. Ranks, counts, labels, species, groups and warnings are equal.
- `mp2_metric`, `mp2_frame`, `mp2_leakage`, `ci_metric` and `cc_metric` are identical in all 13, 55 and 33 records; thresholds made from computed energies move with them by rounding.
- *Branch:* the occupied projectors of all 199 pairs with densities, by the [distance of the plan](#metric-budgets), differ by less than 1e-3, except in 11 pairs of OH in STO-3G without symmetry: 0.56 to 1.2. There the direction of the open $\pi$ orbital is arbitrary. After one rotation about the axis, common to both spins as in the [comparison between types](#cross-type-comparison), at most 2.9e-6 (binary32) and 2.8e-14 (binary64) are left.
- *Samples:* at most 0.0052 of $B_{\mathrm S}$, $3.2\cdot10^{-5}$ of $B_{\mathrm c}$ and $9\cdot10^{-4}$ of $B_{\mathrm I}$.

<a id="metric-measured"></a>
### The two limits, measured again

Instrumented copies of the new programs wrote the defect of every test: 17 molecules or bases (water, acetylene, propyne, benzene, butadiyne and chains of 8 and 10 H in 6-31G and cc-pVDZ, butadiyne with two dropped modes, two four-H systems), symmetry on, off, in a subgroup and in $C_1$,
MP2, CI and CC, up to four types, and a beryllium atom with three uncontracted bases; 308 runs. The largest metric defects in units of $\tau_X$:

| Vectors | binary32 | binary64 | binary128 | MPFR(256) |
| --- | ---: | ---: | ---: | ---: |
| $X$ after the correction | 0.057 | 0.050 | 0.052 | 0.068 |
| Orbitals, symmetry off | 0.12 | 0.21 | 0.13 | 0.10 |
| Orbitals, symmetry on | **0.51** | 0.35 | 0.18 | 0.34 |

- **The 0.27 of the trial is not confirmed for symmetry on.** The defect there comes from the retained transform, not from $X$: a defect of $U$ up to $a_n/2$ is left as it is by [design](../design/symmetry.md#metric-step), and butadiyne in cc-pVDZ has 0.49 $a_n$ in binary32. The margin of $\tau_X$ is then two, not four. No correct orbital was refused.
- *Beryllium.* With the 82 functions of the design the first Fock matrix has a forbidden block of $1.66e\operatorname{cond}_{\mathrm r}$ in binary64 and 1.11 in binary128, and is refused, as expected; ratios 1.8 and 2.3 are accepted.
- **New: symmetric chains of four H.** With distances 0.5, 0.4 and 0.5 bohr and one $s$ function of exponent 0.05 to 0.3 each ($\operatorname{cond}_{\mathrm r}=5.7\cdot10^4$ to $1.3\cdot10^7$) the group is $D_{\infty h}$ with two species, and the first Fock matrix
  or a later trial operator (exponent 0.3 in binary128: the second) has forbidden blocks of 1.1 to 930 times the limit. These runs are refused; the previous programs refused all of them too. The chain with 0.5, 0.4 and 0.6 bohr has one species and no such test. A large density contributes: its elements grow with the condition number (up to 5.8e5 at exponent 0.05), and
  it magnifies the rounding errors of the integrals and of the sums in $F$, which are then larger than $e\lVert F\rVert$, the size that the [derivation](../derivations/symmetry/point-groups.md#sym-eq-113) assumes. The review recomputed the first $F$ of a binary64 run with 80 digits from the stored integrals.
  At exponent 0.3 the defect of 3.6e-11 falls to 6.8e-15, so that the sums make it. At 0.05 it falls only from 1.9e-6 to 1.7e-6, and to 8.5e-12 if the integrals are made symmetric as well, so that their rounding makes most of it. The parts of the transformation and of the DIIS trial were not separated. With exponent 0.52 (condition number $1.1\cdot10^4$) and with exponent 0.1 and a dropped mode the chain runs, at 0.21 to 0.85 of the limit.
  With exponent 0.05 and cutoff $10^{-5}$ the test of the cut refuses it in binary128 and MPFR, although the cut is closed; the message names a split and rounding as possible causes. Symmetry off runs in the wide types.

### Refused molecules, agreement and budgets

All molecules that the [M9 table](cc.md#reference-metric) names run in binary64 with MP2, symmetry on, off, in a subgroup and in $C_1$; acetylene, butadiyne and the chains also with CCSD(T). Energies against those of the full group at the same projected coordinates; the largest difference in units of its budget:

| Quantity | binary32 | binary64 | binary128 | MPFR(256) |
| --- | --- | --- | --- | --- |
| SCF total | 7.6e-5 of 7.8e-3 (ratio 0.0097) | **4.8e-12 of 1.1e-11** (four H, ratio 0.45) | 4.5e-30 of 3.4e-26 | 7.1e-67 of 1.2e-60 |
| MP2 correlation | 3.2e-6 of 9.5e-4 | 1.3e-12 of 2.3e-10 | 7.0e-31 of 6.6e-24 | 4.9e-68 of 3.4e-56 |
| CCSD correlation | 1.6e-6 of 1.5e-3 | 4.2e-12 of 2.3e-10 | 2.4e-30 of 6.6e-24 | 7.3e-71 of 3.4e-56 |
| Triples | 2.4e-7 of 1.4e-3 | 3.1e-14 of 2.3e-10 | 2.8e-35 of 6.6e-24 | 0 |
| Full CI or CIS roots | 3.8e-5 of 8.6e-3 | 1.9e-12 of 2.4e-10 | 7.6e-31 of 6.6e-24 | 3.5e-67 of 3.4e-56 |

- *Four H, binary64 against binary128:* at most 1.3e-11 (SCF), 1.6e-11 (CCSD) and 1.2e-11 (roots) of a budget above 5.4e-10. Rank, counts and exit status agree in all pairs.
- **Branches.** The distance is that of the plan: for each spin the Frobenius norm of $S^{1/2}(P-P')S^{1/2}$, with the densities of the outputs ($P$ is half the total density in RHF) and $S$ computed by `mahoqc-integrals` in binary64.
  All 146 closed-shell pairs are inside the margin of 1e-3 and are compared: 22 in binary32 (largest distance 8.9e-5, acetylene cc-pVDZ), 61 in binary64 (3.2e-11), 35 in binary128 (3.6e-26) and 28 in MPFR(256) (1e-58).
  The four H atoms in binary64 and binary128 differ by at most 7.6e-11. A distance from overlaps of orbitals by a formula for exactly orthonormal ones would not do in binary32: it turns a metric defect of $10^{-6}$ into $10^{-3}$, the margin itself.
- *Triplets* are outside the plan, whose new molecules are closed shells. Four of the eight pairs (chains of 8 and 10 H) are inside the margin, and the SCF and CCSD energies agree to 1.0e-5 and 7e-7 hartree in binary32 and to 1.4e-14 and 8e-16 in binary64. Acetylene differs by 0.23 to 1.41 in three types,
  with SCF energies equal to 5.5e-5, 9e-14 and 9e-33 hartree in binary32, binary64 and binary128, as different components of a degenerate state would.
- **Triplet of butadiyne: two solutions.** ROHF, 6-31G, binary64. With symmetry on the SCF finds a partial multiplet, descends to $D_{2h}$ and converges to −152.258267029432 hartree (residual 6.7e-12); with symmetry off it converges to −152.291431002474 (1.1e-11). Off is **0.033164 hartree lower**, and
  the projectors differ by 0.20 (alpha) and 1.46 (beta). These are different solutions, not rounding and not only another direction; whether either is a minimum was not tested. The energies are not compared with a budget. The previous program gives the same energy off, to 1e-13 hartree, so that this solution
  is older than the step. On, it refuses the frame (defect 3.6e-13, limit 2.8e-13), so that it is not known which solution it would have found. In binary32 the run with symmetry on ends in CCSD and the run off in the SCF, both without convergence.
- *Still not running:* in **binary32** most molecules of the list end in "did not converge" or in a range failure of the integrals or of the MP2 transformation, after the metric has passed. Four H at full rank does not converge in binary32, binary64 and binary128, on or off; in MPFR(256) it runs.
  The triplet of the four H atoms is refused by the reduction limit of [CC](cc.md#metric-results).
- *Displaced acetylene,* symmetry off, 24 displacements of the frequencies in each of 6-31G and cc-pVDZ, binary64: the previous program refuses 36 of 48, the new one none. Against $C_1$ the energies agree to 3.2e-13 hartree and the projectors to 3.8e-11, for the 32 that run there. (With symmetry on the detection fails for the other 16, before and after.)

### Restart

| Source, reader | Result |
| --- | --- |
| Previous, new | Every file that the previous program could write is read; energies as from the start, within 2.9e-12 hartree in binary64 |
| New, new | All accepted. Four H at full rank in **MPFR(256)**, symmetry on and off, with the unchanged limit of the species: 2 iterations, difference below 1e-66 hartree |
| New, previous | Read; the previous program then refuses the molecules that it refused before |

Eight systems, symmetry on and off, up to four types. The commutators of the restart orbitals of the four H atoms reach 6 times their own limit $a_{2n}\sqrt r$ and need the wider one. That chain has one species, so that its species test is trivial; in the symmetric chains above, which have two, the species test reaches at most 0.14 of its unchanged limit and all six runs pass.

<a id="metric-iterations"></a>
### Iterations in binary32, symmetry off

32 equivalent inputs per molecule: four OpenBLAS kernels (Zen, Haswell, Sandy Bridge, Nehalem), four translations, two orders of the atoms. The noise of the uncompensated Fock sums decides when a run falls below the threshold.

| Molecule | Previous: median, mean, largest | New: median, mean, largest | Inputs with fewer, equal, more iterations |
| --- | --- | --- | --- |
| Water cc-pVDZ | 9, 9.8, 14 | 9, 9.7, 14 | 9, 14, 9 |
| Acetylene 6-31G | 9.5, 10.0, 14 | 11, 11.4, 18 | 11, 1, 20 |
| Acetylene cc-pVDZ | 27, 34.0, 92 | 27.5, 40.6, 116 | 14, 1, 17 |
| 8 H cc-pVDZ | 10, 11.0, 18 | 11.5, 12.2, 22 | 11, 2, 19 |
| 10 H cc-pVDZ | 42, 46.0, 152 | 23, 32.8, 114 | 21, 0, 11 |
| Propyne 6-31G, 200 for "did not converge" | 118.5, 132.3; 14 fail | 131.5, 125.0; 14 fail | 12, 11, 9 |

Together 78 inputs need fewer iterations, 29 the same and 85 more. Single inputs change in both directions, and with a low `max_iterations` some succeed only before or only now. No convergence limit was changed.

<a id="metric-times"></a>
### Times

`mahoqc-mp2`, symmetry on, binary64, one thread, run alone, previous and new in turn:

| Molecule | Previous | New | SCF iterations, both |
| --- | --- | --- | ---: |
| Propyne cc-pVDZ, 62 functions | 10.9, 10.9, 11.1 s | 11.0, 10.8, 11.1 s | 19 |
| Benzene cc-pVDZ, 114 functions | 153.8, 157.6 s | 153.7, 156.1 s | 16 |

No difference beyond the scatter. In binary32 with symmetry off the time follows the [number of iterations](#metric-iterations).

<a id="metric-mutations"></a>
### Mutations

116 changes of the code, one at a time on a scratch copy (Release, all types), after a clean run: product and correction 16, limits 19, SCF 17, handover 9, MP2 14, CI 6, CC 2, adaptation 33. Each ran the module tests of `linalg`, `scf`, `symmetry`, `scf_gradient`, `posthf`, MP2, CI and CC and the handover test.

- **All 116 are found by module tests.** A written loop in place of the accurate product is found in each of its uses: correction, final SCF test, restart, adaptation, MP2 metric, MP2 slices, CI metric, CI levels. So is `linalg::multiply` in the three uses tried, with this OpenBLAS.
- **Handover:** zero and $\max(\tau_X,e\operatorname{cond}_{\mathrm r})$ are found for all four paths of the [plan](#metric-fixtures): `scf-symmetry-handover` for the first adaptation and the descent, `scf_gradient-optimization-provider`, `mp2-blocks`.
- *Found only after tests were added:* `mp2_metric` and `mp2_leakage` with $a_K$; the test of generators in $X$ with $a_K$ or left out, once the test over AOs comes before it (two nearly dependent $p$ shells); and the five below.
- **Five are found only by tests of a private stage** with a frame or transform given to it: the target $\tau_X$ in place of $\tau_X/2$ and the missing test of the corrected defect in `reduce_overlap`; in `adapt` the missing tests of the returned transform and of $U^TU$, and the former before the last correction.
  No molecule is known that reaches these tests. They are defensive, and their tests show that they stand at the right place, not that they are needed.

<a id="metric-cases"></a>
### Regression cases (part 3)

Six [cases](../design/regression-harness.md#metric-step), nine runs, made after the code. References from a clean clone of `da785da`, GCC 15.2 Release with all types. No existing case, tolerance or reference changed.

**Tolerances**, in hartree. $B_{\mathrm S}$, $B_{\mathrm c}$ and $B_{\mathrm I}$ are the [budgets](#metric-budgets) of the plan, evaluated for each case and never rounded up. "Neighbour" is the tolerance of the other cases of the directory; the stricter of the two is used.

| Case, type | $\operatorname{cond}_{\mathrm r}$ | $B_{\mathrm S}$ | SCF energy | $B_{\mathrm c}$, for CI $B_{\mathrm I}$ | Correlation parts, totals, root | Neighbour |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| Six H, binary64 | 1.06e6 | 2.028e-11 | 2.02e-11 | 2.34e-10 | 1e-10 | 1e-10 |
| Four H, dropped mode, MP2, binary64 | 1.18e4 | 1.054e-11 | 1.05e-11 | 2.33e-10 | 1e-10 | 1e-10 |
| The same, binary128 | 1.18e4 | 3.410e-26 | 3.41e-26 | 6.62e-24 | 3e-24 | None in M6; `ci-precision` 3e-24 |
| Four H, full rank, binary64 | 4.18e4 | 1.169e-11 | 1.16e-11 | 2.33e-10 | 1e-10 | 1e-10 |
| The same, MPFR(256) | 4.18e4 | 1.244e-60 | 1.24e-60 | 3.43e-56 | 1.5e-56 | None in M6; `ci-precision` 1.5e-56 |
| Four H, full CI, binary64 | 1.18e4 | 1.054e-11 | 1.05e-11 | 2.43e-10 | 1e-10 | 1e-10 |
| Acetylene, CCSD(T), binary64 | 3.30e3 | 2.395e-11 | 2.39e-11 | 2.330e-10 | 2.33e-10; totals 2.4e-10 | 2.4e-10 |

- *Totals of acetylene:* the budget is $B_{\mathrm S}+B_{\mathrm c}$, 2.57e-10; the neighbour is stricter.
- *The budget between types is not used.* The first version added $32Ke\operatorname{cond}_{\mathrm r}\max(1,W)$, 5.4e-10 and 3.2e-9, for the four H atoms in binary64. The plan has it only for binary64 against binary128, and a case compares equal types. The review found this; the addition was removed before the cases were committed.
- *Between types,* stored binary64 minus the wider reference: at most 2.2e-11 (SCF), 1.5e-11 (MP2) and 2.7e-11 (total), within that budget. The harness measures this and does not judge it.
- *Other quantities.* Total density of acetylene 2.4e-10 and $\langle\hat S^2\rangle$ 1.2e-7, as in the neighbours; the plan has no budget for them. Nuclear repulsion in the CI case 1e-10. Empty spin sectors exactly zero. Rank, dropped modes, counts, spin and block plan exactly.
- *Not compared:* coefficients, single orbitals and amplitudes, which depend on phases or on a choice within a degenerate space; planned bytes in cases with two types, since they depend on the type.

**Symmetry on and off**, by the [procedure of the plan](#metric-budgets): the run off reads the projected geometry of the run on, in bohr. Programs of `da785da`, GCC Release. Rank and dropped modes agree in all pairs. The distance is that of the occupied projectors in the overlap metric, margin 1e-3.
This is a statement of this record; the harness compares each run only with its own reference.

| System | Distance | SCF, on minus off | Budget | Correlation or root, on minus off | Budget |
| --- | ---: | ---: | ---: | ---: | ---: |
| Six H, binary64 | 2.0e-12 | -1.1e-13 | 2.0e-11 | -4.7e-13 (MP2) | 2.3e-10 |
| Four H, dropped mode, binary64 | 1.3e-11 | 5.1e-12 | 1.1e-11 | 1.1e-12 (MP2); -7.9e-12 (full CI) | 2.3e-10; 2.4e-10 |
| The same, binary128 | 3.6e-29 | 4.7e-30 | 3.4e-26 | 1.5e-30 (MP2) | 6.6e-24 |
| Four H, full rank, binary64 | 2.9e-12 | 7.5e-13 | 1.2e-11 | 2.1e-12 (MP2) | 2.3e-10 |
| The same, MPFR(256) | 6.3e-72 | -1.0e-73 | 1.2e-60 | -1.0e-73 (MP2) | 3.4e-56 |
| Acetylene, binary64 | 1.7e-12 | -1.4e-14, one spacing | 2.4e-11 | -1.7e-16 (CCSD); -8.3e-17 (triples) | 2.3e-10 |

**Kernels.** All nine runs pass with the 12 OpenBLAS kernels that this processor can run (Zen, Haswell, Sandy Bridge, Nehalem, Prescott, Core2, Penryn, Dunnington, Atom, Nano, Barcelona, Bobcat), in GCC Release and in GCC Debug with sanitizers, both with all types; the six in binary64 also in Clang Release and in GCC Debug with sanitizers without the wide types.
Largest changes in hartree: SCF 7.3e-12 of 1.05e-11, four H with a dropped mode, symmetry off, Core2; relative energy of the CI root 1.4e-11 of 1e-10; six H 3.6e-13; acetylene 1.4e-13. The wide types do not change, since they do not use OpenBLAS.
The SCF tolerance of the four H atoms is thus only 1.4 times the largest change. If another processor exceeds it, the plan asks for an explanation, not for a wider tolerance. SkylakeX and Cooper Lake could not be tested: the processor has no AVX-512. The binary64 programs stop there with an illegal instruction and without output; the three wide runs pass, but do not use OpenBLAS and so say nothing about these kernels.

**The cases detect.** With the programs of M9 every run is refused with `numerical_failure` on all 12 kernels, except acetylene, which succeeds with Sandy Bridge and Atom. Changes of the present code on a scratch copy, kernels Zen, Nehalem and Sandy Bridge, with the tolerances above; an unchanged copy passes.
"Ordinary product" is `linalg::multiply`, which calls OpenBLAS in binary64, so that hits on single kernels depend on its order of operations. The table is what was seen, not a complete list of what the cases can find:

| Change | Runs that fail |
| --- | --- |
| Correction lost | All nine; acetylene with Zen only |
| Correction with an ordinary product | Six H; four H at full rank in MPFR(256), and in binary64 on two kernels; full CI of four H on one |
| Invariance limit not handed to the SCF, or not handed on by the adaptation | Six H |
| Ordinary product in the CI levels | Full CI of four H |
| Ordinary product in the MP2 metric | Six H; four H at full rank in MPFR(256), and in binary64 on two kernels; four H with a dropped mode, symmetry off, on one |
| Ordinary product in the MP2 slices | Six H; four H at full rank in binary64 on two kernels |
| Metric limit without the condition number | Six H or four H at full rank, on one kernel each |
| Dropped mode kept | All five runs with a dropped mode |

Two further changes are found by no case, only by the [module tests](#metric-mutations): an ordinary product in the CI metric, and the adaptation without the wider limit for its own tests. The product in the MP2 metric is that of CC, too; acetylene passes with the ordinary one, so that no case finds this change in CC.
With a distance of 1.3 bohr, tried first, six H found the lost invariance limit on one kernel of two. At 1 bohr the forbidden blocks, measured with the instrumented programs of part 2, are 26 to 54 times the limit without the condition number, and at most 0.05 of the one in use.

**Times**, alone, elapsed; the largest of three:

| Run | GCC Release, all types | Clang Release | Sanitizers | Sanitizers, all types |
| --- | ---: | ---: | ---: | ---: |
| Six H | 0.34 s | 0.32 s | 9.8 s | 9.9 s |
| Acetylene | 0.41 s | 0.39 s | 8.6 s | 8.6 s |
| Four H, each run | at most 0.16 s | 0.10 s | 0.21 s | at most 0.73 s |
| Butadiyne 6-31G, program alone, once, no case | 2.3 s | 1.9 s | 78 s | 79 s |

Processor AMD Ryzen Threadripper 3970X, load 6 from other work. The CPU time of a test in GCC Release is below 0.5 s, so that all six cases are [`fast`](../design/regression-harness.md#measuring-the-speed). They add about 20 s of work to a run with sanitizers.

**Butadiyne** in 6-31G, which the plan named, is not a case because of its time. The owner accepted six H in its place on 2026-12-26. It was run once [at the closure of the step](#metric-butadiyne), outside the suite: `mahoqc-mp2` with symmetry on, in GCC Release and in GCC Debug with sanitizers. The chain of six H is a model system. It does not have what butadiyne adds, an ordinary molecule with inner shells and valence in one frame that M9 refused with symmetry on.
The review reproduced RHF and MP2 of the chain with PySCF within 1.3e-11 hartree.

<a id="metric-higher-roots"></a>
**Found: excited roots of the four H atoms miss the budget between types.** The [budget](#metric-budgets) for binary64 against binary128 is 7.8e-10 hartree. Six singlet roots, symmetry on, binary64 minus binary128, in $10^{-12}$ hartree:

| Root | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Programs of `da785da` | -73 | -135 | **-1276** | -320 | **-1215** | **-1027** |
| Independent program, binary64 repulsion integrals of MahoQC, else exact | -69 | -131 | -1254 | -312 | -1193 | -1007 |
| The same, binary64 overlap and one-electron integrals only | -0.2 | -0.7 | -1.2 | -0.6 | -1.2 | -1.1 |
| The same, all integrals from binary128, rounded once to binary64 | 4 | 8 | 76 | 19 | 73 | 62 |

- **Missed:** roots 3, 5 and 6. The budget is not widened, and these roots are not compared by a case, which holds the lowest one only. (Part 2 measured 1.2e-11 for that root with the coordinates given in bohr, which are rounded otherwise.)
- *Independent program.* Written by the review outside the repository, run again by the judge: integrals over $s$ functions with 55 digits, transformation in this precision, then its own SCF and full CI. The binary128 roots of MahoQC agree with it within 2e-15 hartree.
- *Cause.* The ordinary rounding of the AO repulsion integrals in binary64, at most 2.7e-16 each, magnified by the weak mode. An orbital with a large part of this mode enters $(33|33)$ four times; each factor can grow as the inverse square root of the smallest retained eigenvalue, so that the error can grow with the square of the condition number. The budget is linear.
  $(33|33)$ is wrong by 1.0e-9, and root 3 is 95 % the determinant with two electrons in this orbital.
- *Not a fault of the step.* The AO integrals of the programs of M9 are identical. M9 itself refuses this calculation, so that its roots cannot be compared. The limits of the step test the metric and the symmetry, not this loss.
- Symmetry on and off agree within 8.9e-11 for all six roots, since both use the same integrals. This agreement therefore says nothing about the loss.

<a id="metric-external"></a>
**External comparison**, 2026-12-26, PySCF 2.15.1 and NumPy 2.5.5 as a black box, 6-31G, one thread, programs of `da785da`. Functions, settings, guards and limits are those of [`compare-mp2.py`](../../tools/blackbox/compare-mp2.py) ([record](mp2.md#external-mp2)) and [`compare-cc.py`](../../tools/blackbox/compare-cc.py) ([record](cc.md#external-cc)).
A driver outside the repository called them with two other systems; for MP2 it also replaced the name of the expected basis file, which the tool fixes to STO-3G. Both tools need the projected geometry, so that acetylene ran with symmetry on. MahoQC minus PySCF in hartree, limit $10^{-8}$ for each energy:

| System | Hartree–Fock | Correlation | Total | Further | Projector, limit 1e-7 | Between settings, limit 1e-9 |
| --- | ---: | ---: | ---: | --- | ---: | ---: |
| Butadiyne, MP2 | 5.4e-13 | -5.0e-13 | 2.8e-14 | same spin 2.5e-14, opposite spin -5.3e-13 | 2.0e-11 | 5.4e-12 |
| Acetylene, two frozen pairs | -5.7e-14 | 5.4e-13 (CCSD) | 4.8e-13 (CCSD) | (T) 5.3e-14, CCSD(T) 5.4e-13 | 4.2e-12 | 6.6e-11 |

First and only run. No package source was opened, and no stored reference comes from it.

### What is not shown

- The limits stay empirical. No molecule above 114 functions, no strongly diffuse basis and no finite group with a condition number above $10^5$, except as a subgroup of a linear molecule, was run.
- Kernels other than Zen were used only for the iterations in binary32 and for the [regression cases](#metric-cases).
- The [fault experiment](symmetry.md#metric-results) changes single directions; it is no bound.
- The budget between types does not hold for three [excited roots](#metric-higher-roots) of the four H atoms. That the lowest root keeps it is a measurement for this system, not a general statement about ground states.

<a id="metric-closure"></a>
## Metric step: closure run, 2026-12-26

Part 4. The complete suites and the long tests were run by Claude Code, the rest by Pi, Claude Opus 5.6, which also wrote this record; all on commit `444a368`, the state after part 3. After `444a368` only documents changed.
Review of this part: Pi, GPT 6.3 Astra reviewed the texts, ran the changed examples and butadiyne again and checked every row of the test logs; Pi, Claude Opus 5.6, the model of the implementer, judged the findings, entered the corrections and completed this record from the logs. These last corrections have not been reviewed again.
Review and judgement are of the documents and are not the acceptance of the step.

**Complete suites**, regressions of M0 to M9 and of this step included, one BLAS thread, in the Ubuntu 26.04 environment of the CI (GCC 15.2, Clang 21.1, OpenBLAS with 64-bit integers):

| Configuration | Passed / total | Regressions | `ctest` | Suite wall time (s) |
| --- | ---: | ---: | --- | ---: |
| GCC Debug with sanitizers, two types (`pi-dev`) | 543/543 | 209 | `-j3` | 1473.87 |
| Clang Release, two types (`pi-clang`) | 543/543 | 209 | `-j2` | 242.93 |
| GCC Debug with sanitizers, all types (`pi-full`) | 749/749 | 309 | `-j7` | 1357.93 |
| GCC Release, all types (`pi-full-release`) | 749/749 | 309 | `-j2` | 558.97 |

No test failed or was skipped. The suites ran side by side with other work on a shared host with 64 cores. The regressions are 156 cases, six of them new, in the scalar types of each build. The builds were incremental and gave no compiler warning; a complete one is that of the [installation page](#metric-installation).

**Tests above the [roughly 30 s target](README.md#test-run-time):** 59 in `pi-full`, 24 of them also in `pi-dev`, none in the two Release builds. All four suites took longer than the target of about 2 min. On 2026-12-27 the owner accepted them as an exception for this run only. No test was shortened, relabelled or dropped.

- *47 are those of the [table of M9](cc.md#closure-timing)*, all of them. In `pi-full` they took 0.93 to 1.34 times the time given there, median 1.15; the longest is `scf-symmetry-split-53` with 492 s (`pi-dev`: 501 s). In `pi-dev` 20 of them are above 30 s, in M9 19; the additional one is `rdm-ci-states-oracle` with 34.4 s.
- *12 were below 30 s in M9.* They are in the table below, CTest wall seconds, bold above 30 s; a dash marks a test not registered there. The last column is a second run of only these 12 in `pi-full`, four at a time, with the other work of this step confined; all passed, all below 30 s, but by at most 2.5 s.
  A first repetition, 30.1 to 35.2 s, ran while the host was overloaded and is no evidence of their speed. The load is thus the probable cause; it was not separated from the changes of the step.

| Test | `pi-dev` | `pi-full` | `pi-full`, second run |
| --- | ---: | ---: | ---: |
| `cc-closed-shell-mpfr` | – | **35.57** | 28.71 |
| `cc-executable-schema` | 29.26 | **35.51** | 29.80 |
| `integrals-derivatives` | 4.42 | **34.71** | 29.30 |
| `optimize-executable-ammonia-binary32-24` | **35.99** | **34.51** | 29.77 |
| `cc-molecules-mpfr` | – | **34.28** | 28.94 |
| `symmetry-species-poly-53` | **34.84** | **33.45** | 29.61 |
| `regression:sym-rhf-methane:mpfr-256` | – | **33.29** | 29.06 |
| `scf_gradient-executable-invariance-binary128-113` | – | **32.89** | 29.53 |
| `optimize-executable-open-shell-binary64-53` | **30.62** | **32.57** | 29.14 |
| `ci-oracle-hamiltonian` | 9.82 | **32.05** | 29.61 |
| `regression:sym-uhf-o2:mpfr-256` | – | **31.74** | 27.52 |
| `symmetry-species-poly-24` | **42.64** | **31.55** | 29.42 |

**Long tests:** job `long` of the CI, started by hand, run [51943082746](https://github.com/nakatamaho/mahoqc/actions/runs/51943082746) of `444a368`: success, 20 of 20 in 2758 s of test time, none skipped.

**CI of the pushed commit:** run [51943072039](https://github.com/nakatamaho/mahoqc/actions/runs/51943072039) of `444a368`, success, no test skipped: 543 of 543 in `clang` and in `checks` (GCC Debug with sanitizers, two types), 749 of 749 in `full-release` and in `full` (GCC Debug with sanitizers, all types).
The job `full` took 134 minutes, 77 in the run before; the tests common to both took about 1.8 times as long, the new ones 18 s together. The six new cases pass. The log does not name the processor.
Its processors may have AVX-512, whose OpenBLAS kernels are untested here ([kernels](#metric-cases)).

<a id="metric-butadiyne"></a>
**Butadiyne** in 6-31G, `mahoqc-mp2`, RHF, symmetry on, binary64, once in each build, outside the suite:

| Build | Exit status | Hartree–Fock | MP2 correlation | Total | SCF iterations | Elapsed, shared host |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| GCC Release, all types | 0 | -152.4473195075713 | -0.3624072187714661 | -152.80972672634277 | 19 | 3.9 s |
| GCC Debug with sanitizers, all types | 0 | -152.4473195075713 | -0.3624072187714661 | -152.80972672634277 | 19 | 90 s |

- Both outputs are equal bit for bit, apart from the [`run`](../manual/outputs.md#run-record) record; so is the density file. The sanitizers report nothing.
- *Against the record:* the two energies are, digit for digit, those of the run with symmetry on in the [comparison of part 2](#metric-results). Minus those of [PySCF](#metric-external), -152.44731950757185 and -0.36240721877096393, they differ by 5.4e-13 and -5.0e-13 hartree, the numbers recorded there.
- The group is $D_{\infty h}$, and the only warning is that of a constrained SCF.

<a id="metric-manual"></a>
**Manual.** All 18 pages were read against the code. Commands and examples were run with a Release build of a clean clone of `444a368` with all types: the shell and Python blocks, the examples, the quoted messages, limits and thresholds, by about 500 comparisons, and the commands of all 38 samples, which succeed. The printed digits of the numbers were compared one by one, 82 comparisons.

- *Wrong after part 2, corrected:* the last printed digits of water, OH, ammonia, O2, of the gradient and optimization examples and of one CI example, by at most 2e-13 in binary64; in binary32 water in cc-pVDZ (4e-5 hartree, 9 iterations in place of 10) and the oxygen gradient of water (2.0e-6 hartree/bohr). The cause is part 2: the programs of M9 give all old digits on the same computer. The new digits were compared again, without a difference.
- *Incomplete, completed:* seven messages of the symmetry stage in the [table for nearly dependent bases](../manual/mahoqc-scf.md#nearly-dependent-bases), and that one of the five wider tests is in `mahoqc-mp2`; the label `apps`, which has a second test; the row for this step in the [table of features](../manual/README.md#features). After the review: the messages of the projector, reconstruction and leakage tests of [`mahoqc-mp2`](../manual/mahoqc-mp2.md#warnings-errors-and-exit-status), those for nonfinite defects, and the [exceptions](../manual/symmetry.md#nearly-dependent-bases) without defect and limit.
- *Checked anew:* the statement on binary32 for the M3 cases (largest differences observed about 2.6e-5 hartree and 3.5e-7 relative), ethylene in binary32 (8 CCSD iterations), and the [excited roots](#metric-higher-roots), equal to the table there.
- *Seen in runs of four H atoms:* the messages for the loss before the correction, forbidden blocks and a cut that cannot be verified. The other messages of the table were compared with the code only.
- *Not repeated:* CPU times and memory in the page on [precision](../manual/precision.md#cost), measured on another computer in M5, and the measurements that the page of [`mahoqc-cc`](../manual/mahoqc-cc.md#limits-per-scalar-type) quotes from the record of M9.
- *"Verified at M9" stays.* The [rule](../../AGENTS.md#docsmanual) lets each page name the *milestone* at which it was last verified. This step is none, and M10 has not started, so that "M10" would be false. That the pages were read again is said here and in the [index of the manual](../manual/README.md).

<a id="metric-installation"></a>
**Installation page.** Its commands ran in another new clone of `444a368`, with four compilers at a time, without a warning:

| Command | Result |
| --- | --- |
| Developer preset: configure, build | Passed; 543 tests listed |
| Release build with four types: revision from the build manifest, configure, build, `cmake --install` | Passed; revision `f1575f6`; 749 tests listed; executables, basis-set and isotope data at the documented paths |
| Installed `mahoqc-frequencies` on `freq-rhf-water-sto3g` and `mahoqc-cc` on `cc-water-frozen`, data variables unset | Exit status 0 |
| `--version` of the eleven installed programs | `20261226-m010-dev (444a368)`, exit status 0 |
| `run-regression.py --case cc-li-rohf-binary128 --scalar-type binary32` | 1 of 1 passed |
| `run-regression.py --milestone M9 --enabled-types binary64` | 155 of 155 passed: the 149 of the closure of M9 and the six new cases |
| Build with long tests: configure, build | Passed; 20 tests with the label `long` listed |
| Label selections in the Release build | `-L M3` lists 84 tests, `-L regression` 310, that is 309 runs and the check of their files |

`ctest` itself was only listed here, since the suites above run the same tests. The MPLAPACK installation existed already; `build-mplapack.sh` was not run again. Clang is not part of the page.

### Acceptance list

The [list of the plan](#metric-acceptance), with the evidence:

| Item | Evidence | Limited or open |
| --- | --- | --- |
| Tests of the changed modules in every configuration | [Part 2](#metric-tests), and the complete suites above | |
| Mutations found or named | [116 in module tests](#metric-mutations), [11 against the cases](#metric-cases) | Five are found only by tests of a private stage |
| Manual and records in the commits of the code | `da785da`, `444a368` | The digits and messages above were corrected only at the closure |
| Planned cases with references from committed programs | [Six cases, nine runs](#metric-cases) from `da785da` | Six H atoms in place of butadiyne, accepted by the owner on 2026-12-26 |
| Stored references kept if every comparison passes | [262 of 262](#metric-previous) | |
| Complete suites once at the end | Above | 59 tests above the target time; accepted for this run only |
| Acceptance by the owner | Accepted on 2026-12-27 | |

Nothing is open for this step.
Known and not repaired: the budget between types is missed by [three excited roots](#metric-higher-roots); correct runs of very ill-conditioned systems [can be refused](#metric-measured). Documents and code were written, reviewed and judged by AI agents only. No human has read the sources or the derivation.

No other quantum chemistry program's source code was read, run beyond the documented interface, or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

<a id="diis-history"></a>
## Length of the DIIS history (2026-12-28)

Up to 30 stored pairs in place of 8 in types with more than 53 bits, below a gate of the residual; binary32 and binary64 keep 8 ([rule](../design/scf.md#diis-length)). The number 30 is an owner decision of 2026-12-28; the gate was added after the review. Investigated and written by Pi, Claude Opus 5.6, in two sessions, with 30 pairs from the first step; reviewed by Pi, GPT 6.3 Astra, which found that this [loses convergence or changes the state](#diis-gate) of stretched molecules; judged by Pi, Claude Opus 5.6, in a further session, which added the gate and made all runs of this section again unless a paragraph says otherwise.

### Cause

*Seen in M10, part C.* With 512 bits an SCF from the orbitals of a neighboring point, displaced by $2^{-41}$ bohr, took 121 to 123 steps for water and NH2 (default start: 71 and 73), and OH with UHF did not converge in 200 (default start: 24 or 25).

*Account.* Let $n$ be the number of distinct modes of the linearized iteration that the start excites. In the ideal linear model $n+1$ pairs can end the iteration, if every step adds a direction and the bordered system is solvable; this is [no theorem about the method](../design/scf.md#diis-length). In the runs examined, which start near the solution, fewer pairs gave linear convergence. $n$ was counted from the coupled blocks of the iteration linearized at the solution; the crossover from slow to fast then came where the count puts it (study of 3f92b15 with other limits, from the first step):

| Case, 512 bits, start | $n$ | Steps with $n$ pairs | With $n+1$ |
| --- | ---: | ---: | ---: |
| OH, neighbor | 10 | 115 | 24 |
| Water, default | 8 | 71 | 26 |
| Water, neighbor | 10 | 68 | 24 |
| NH2 ROHF, default | 8 | 73 | 27 |
| NH2 ROHF, neighbor | 14 | 54 | 32 |
| NH3 STO-3G, neighbor | 15 | 67 | 34 |
| NH2 UHF, neighbor | 22 | 94 | 48 |

- *Two starts.* The default start has the symmetry of the displaced molecule, so that the other rotations are absent. Orbitals of the center have its old plane or axis. A displacement in the plane or along the bond is not slow: 18 steps for OH in place of 196.
- *Amplitude.* The review moved H of OH along the bond by a fixed amount and across it by $2^{-q}$ bohr. With $q=8$ the start from the orbitals of the center takes 207 steps with 8 pairs, 93 with 10 and 29 with 11; with $q=300$ 49, 31 and 23; with $q=370$ 21, 22 and 22. The number of rotations is the same: a mode below the threshold costs nothing.
- *Linear model.* DIIS with eight pairs on the linearized iteration alone takes 124, 121 and 234 steps for water, NH2 and OH; the SCF took 122, 121 and 196. OH is slowest because its determinant is a saddle point for the rotations that enter.
- *Counterexample* of the review, checked in exact fractions: for $T=\mathrm{diag}(5/4,-5/4)$ and the first error $(3,1)$ DIIS diverges with 3 and with 8 pairs, by 5/4 for every two steps, since the bordered matrix is singular at every third pair. From $(3,2)$ it ends after three steps.
- *Excluded* in the slow runs of the three small molecules: refused or pruned pairs (none in the slow runs), the limit of the condition number, lost digits in the Gram matrix, the choice of the evicted pair, another form of the error. None of them changed the slow runs by more than a few steps in the good direction.
- *Results before the change are not wrong.* Convergence is tested on the physical residual; the runs that converged slowly reached the same energies.

<a id="diis-gate"></a>
### Eight pairs, 30, and 30 below the gate

The same inputs with three versions of the program that differ in the limit only: 8 pairs, 30 from the first step, and 30 below the gate of $2^{-36}$ hartree. Default start and thresholds, symmetry off, limit of 200 steps. "Another state" is an energy that differs by more than $10^{-10}$ hartree. The first five rows are the scans of the review, repeated; the sixth and seventh are the third and fifth with 256 bits, and the last three were added by the judge. The scans hold many stretched molecules on purpose; they say nothing about the frequency of such cases.

| Scan | Pairs of runs | Steps, 8 → 30 | Another state | Lost; gained convergence | Steps, 8 → 30 below the gate | Another state | Lost; gained |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| OH and H4 6-31G, water and NH2 STO-3G, several geometries, binary128 | 33 | 1385 → 1144 | 4 | 0; 0 | 1385 → 1040 | 0 | 0; 0 |
| The same, 256 bits | 33 | 2283 → 1321 | 2 | 0; 2 | 2283 → 1165 | 0 | 0; 2 |
| Water STO-3G, H at (1.1, 0.01, $z$) and (-1.2, 0.05, $z+0.15$) bohr, $z$ from 3.1 to 10.0, binary128 | 70 | 3358 → 3618 | 23 | 4; 7 | 3634 → 3452 | 0 | 0; 0 |
| Five of these, 512 bits | 5 | 241 → 326 | 3 | 0; 0 | 241 → 193 | 0 | 0; 0 |
| One bond of water or NH2, and O2, N2, C2, STO-3G, 1.6 to 6 bohr, binary128 | 98 | 2120 → 1772 | 2 | 1; 0 | 2232 → 1899 | 0 | 0; 0 |
| Stretched water, 256 bits | 70 | 3011 → 3079 | 16 | 8; 8 | 3671 → 3163 | 0 | 0; 3 |
| One bond, 256 bits | 98 | 3644 → 2168 | 1 | 2; 0 | 3993 → 2400 | 0 | 0; 1 |
| Water, NH2, OH, O2 with one primitive for each shell, 2 to 8 bohr, binary128 | 95 | 3114 → 2888 | 19 | 2; 10 | 3336 → 2573 | 0 | 0; 11 |
| The same, 256 bits | 95 | 2954 → 2371 | 14 | 6; 12 | 3613 → 2488 | 0 | **1**; 13 |
| The same, 512 bits | 95 | 2009 → 1870 | 10 | 3; 24 | 2480 → 2029 | 0 | 0; 21 |

Steps are summed over the runs that converge in both versions of a column. Examples in binary128, energies in hartree:

| Input | 8 pairs | 30 from the first step | 30 below the gate |
| --- | --- | --- | --- |
| Stretched water, $z=4$ | -74.648589, 21 steps | **-74.646539**, 54 steps | -74.648589, 21 steps |
| The same, $z=8$ | -74.660531, 32 steps | **not converged** in 200, residual 2.0e-3 | -74.660531, 31 steps |
| O2, ROHF, triplet, (0.12, 0.005, 6) bohr | -147.466168, 96 steps | **-147.201733**, 52 steps | -147.466168, 96 steps |

- *Lengths in between, from the first step* (runs of the review): water at $z=7.7$ takes another state with 10 pairs and does not converge with 12, 16 and 20; at $z=4$ the state changes with 16; O2 does not converge with 10 and changes the state with 12, 16 and 20.
- *The exception.* O2, ROHF, one primitive for each shell, (0.12, 0.005, 5) bohr, 256 bits: 53 steps with eight pairs, no convergence in 200 below the gate nor with 30 from the first step. From step 28 the residual is near $10^{-46}$ and the energy changes by $2.4\cdot10^{-5}$ hartree and back: the occupation hops between determinants that are all stationary by symmetry, and at times to one 0.23 hartree higher, with eight pairs as well. That run ends when two steps in a row happen to stay. Its state lies 0.33 hartree above the one that the same molecule reaches in binary128 below the gate.
- *A residual that rises above the gate again* occurred in 10 of 692 runs with the gate (all scans of the table), all in the last three rows; nine of them do not converge, of which eight do not with eight pairs either. In these ten the variant that keeps its long history above the gate converged in one more case, NH2 at 8 bohr in binary128, and took 146 in place of 142 steps in the other one that converges. In the runs without a rise it is the same. The rule without memory was taken, since it keeps the promise of eight pairs above the gate.

*Runs of the study.* Eleven small molecules at a point displaced in all coordinates by $h$, with 0.001, 0.01 and 0.1 bohr; sums of steps from the default start / from the orbitals of the center, limit of the steps raised to 2000:

| Type | $h$, bohr | 8 pairs | 30 from the first step | 30 below the gate |
| --- | ---: | ---: | ---: | ---: |
| binary128 | 0.001 | 335 / 414 | 263 / 266 | 267 / 282 |
| | 0.01 | 340 / 441 | 265 / 280 | 268 / 302 |
| | 0.1 | 338 / 446 | 271 / 295 | 274 / 317 |
| 256 bits | 0.001 | 716 / 1007 | 394 / 470 | 401 / 472 |
| | 0.01 | 732 / 1028 | 400 / 472 | 409 / 492 |
| | 0.1 | 716 / 1046 | 411 / 486 | 408 / 516 |
| 512 bits | 0.001 | 1386 / 2035 | 560 / 776 | 573 / 799 |
| | 0.01 | 1400 / 2072 | 587 / 780 | 601 / 818 |
| | 0.1 | 1373 / 2099 | 577 / 794 | 602 / 832 |

Every run converges, all three versions reach the same state from the same start, and below the gate no run takes more than one step more than with eight pairs. With 512 bits, these cases and those of part C of M10 with the tighter thresholds of its energy differences, 29 runs with eight pairs need more than 200 steps, the longest 395; below the gate none does, the longest 183 (NH2, $^2A_1$, UHF, 6-31G).

*Cost.* Fewer steps are not always less time, since the extrapolation of 30 pairs costs more. User time in seconds of whole runs, GCC Release, one thread, three runs each on a shared host:

| Run | 8 pairs | 30 from the first step | 30 below the gate |
| --- | ---: | ---: | ---: |
| Water, RHF, cc-pVDZ, binary128 | 3.3 to 3.7 | 3.3 to 3.7 | 3.2 to 3.5 |
| The same, 256 bits | 18 to 20 | 18 to 20 | 18 to 20 |
| The same, 512 bits | 36 to 38 | 36 to 37 | 34 to 37 |
| NH2, UHF, 6-31G, 512 bits, three SCF runs of 717, 424 and 446 steps together | 25 to 29 | 34 to 38 | 33 to 37 |

A trial with a full history whose pairs are all pruned one by one costs 29 small eigenproblems; it took 0.18 s in binary128 and 0.40 s with 512 bits in a measurement of the review with 24 functions and two spins, against 0.02 and 0.04 s if the first solve is accepted. The next step then starts with one pair.

*What the gate does not do.* It does not make a run in a wide type end in the state of binary64: OH with one primitive for each shell at 4.4 bohr ends at -51.5061 hartree in binary128 and at -51.3135 in binary64, both with eight pairs. The first steps differ by rounding.

<a id="diis-limits-measured"></a>
### Limits for order 31

[`measure_extrapolation`](../../modules/scf/tests/measure_extrapolation.cpp) solves in binary128 and compares with 512 bits: errors with 40 and 600 elements, histories of 2, 8, 16, 24 and 30 pairs, 100 histories for each case (`iteration`: 3 runs of up to 120 steps). The ratio is that of the smallest to the largest magnitude of an eigenvalue. The eigenvalue error is the difference from the eigenvalues that the same Gram matrix has with 512 bits, where it is divided by its largest diagonal element again, relative to the largest one; it includes this division and is not the backward error of the eigensolver. The backward error is that of the solution, known to a factor of two; its upper end is given, and $e/64$ is the smallest value that the search can give. Values in units of $e$, the extreme ones of a family, cut to two or three digits:

| Errors (`FAMILY`) | Solved; refused | Eigenvalues, up to 8 pairs; more | Backward error, up to 8; more | Smallest ratio solved | Largest refused |
| --- | ---: | ---: | ---: | ---: | ---: |
| Independent random numbers (`random`) | 1000; 0 | 4.8; 10.0 | 8; 8 | 6e30 | |
| Random, each error shorter than the one before by a factor of 1 to 10 (`falling`) | 4200; 800 | 5.4; 10.0 | 8; 8 | 4130 | 1 |
| One common error plus a random part of 1 to $10^{-14}$ of its size (`near`) | 8000; 0 | 4.4; 6.2 | 4; 4 | 203 | |
| Powers of a diagonal matrix with eigenvalues in $[0,1]$, $[-1,1]$ and $[-2,2]$ (`powers`) | 2584; 416 | 4.7; 6.4 | 4; 0.5 | 66 | 47 |
| In one dimension less than there are pairs, or in two less, where the matrix is singular (`dependent`) | 400; 400 | 4.2; 5.9 | 4; 4 | 9e24 | 0.2 |
| Those that the method makes on a linear iteration with eigenvalues of $1-T$ from -0.4 to 1.4 (`iteration`) | 1890; 0 | 3.9; 5.6 | 2; 4 | 4e17 | |

- No solution was refused by the tests of the affine sum or of the backward error; every refusal is one of the condition number.
- The largest difference of an eigenvalue is about $5.4e$ for up to 8 pairs and about $10e$ for more, in units of the largest magnitude; an accepted smallest one is above $64e$ in the same units. If the difference bounds the error, the smallest exact eigenvalue is known to 10/54 of itself.
- Near the limit (300 matrices each of three families of the review with 30 errors that approach dependence): 681 solved, 219 refused by the condition number, none by another test; the smallest exact ratio solved is $64.2e$, the largest refused $65.1e$.
- *Loss.* $\lVert\sum c_je_j\rVert^2$ of the computed coefficients minus the least value, square root (not the difference of the two norms), after division by the sum of the coefficients, in parts of the largest error: at most $2\cdot10^{-25}$ for histories of the method itself (`iteration`). It is large where the coefficients are large, of the order of $10^{14}$ in the last cases of `near`: $3\cdot10^{-6}$ with 2, $8\cdot10^{-6}$ with 8 and $1.6\cdot10^{-4}$ with 30 pairs. This comes from the rounding of the Gram matrix, which no limit covers, and is 20 times as large with 30 as with 8 pairs. Such a step is a worse trial.
- *Rounding of the Gram matrix at a singular system.* The review built 30 errors with an exact affine dependence, two large equal elements and many small ones, of $1.5\cdot2^{-57}$. For 64 and 96 functions, with the large elements first in the sums, the small ones are partly lost, and the rounded matrix passes the test of the condition, though the exact one is singular; with the large ones last it is refused. The solver treats the matrix it gets correctly. For the generator of a trial step this means: the affine sum and the finiteness of the trial are tested, so that the trial is an affine combination of the stored operators, but not the best one. Whether the next determinant is accepted depends on its own residual and energy change, which use neither the Gram matrix nor the coefficients. So such a step can cost steps, or lead elsewhere far from the solution; it cannot make an unconverged determinant look converged. The same can happen with eight pairs. The arithmetic was not changed.
- *Runs.* In 105,000 bordered systems of the SCF runs of the investigation, five types and up to 30 pairs, the condition number is the only reason of a refusal, and the backward error was at most $2.5e$, and at most $0.9e$ for more than 16 pairs.

This is a measurement on chosen families, no bound. It was made before the gate, which does not touch the solver.

<a id="diis-tests"></a>
### Tests

| CTest | Content |
| --- | --- |
| [`scf-typed`, `scf-mpfr-512`](../../modules/scf/tests/test_scf.cpp) | Pairs with orthogonal errors one by one up to the limit, 8 or 30, eviction of the oldest at the next, fallback to the newest; the limit for residuals and thresholds below, at and above the gate; return from 30 pairs to eight in one step, alone and in a whole run with prescribed orbitals whose residual rises above the gate after twelve pairs; the trial of a full history bit for bit equal to one whose scale is divided out in every product |
| [`scf-extrapolation`, `scf-extrapolation-512`](../../modules/scf/tests/test_extrapolation.cpp) | [`DII-EQ-002`](../formulation/scf/hartree-fock.md#dii-eq-002) at the largest order: orthogonal errors, for which the sum of the coefficients is tested to $64e$ times the norms too; errors with integer elements, those with each row scaled by half of the factor of the one before, and nearly dependent errors, whose condition number is a factor of 83 (binary32), 89 (binary64) or 267 (wide types) from the limit. The expected coefficients come from two triangular solves in integers and are exact before the last quotient. Errors beyond the limit, and an order of 9 or 31, are refused |
| [`scf-neighbor-start-pairs-*`](../../modules/scf_gradient/tests/test_neighbor_start.cpp) | NH2, UHF, one primitive for each shell, displaced by up to 0.009 bohr in each coordinate, from the orbitals of the center; the number of pairs, evictions and prunings of every step against the rule, with the gate written as $2^{-36}$ in the test. At most 8 pairs in 23 steps of binary64, 23 in 38 steps of binary128, 26 in 50 with 256 bits, and 30 in 62 with 512, where the oldest leave |
| `scf-neighbor-start-oh-256`, `-512` (the same file) | OH, UHF, in the same way: fewer than 50 steps with default thresholds and the default limit of 200. It takes 30 and 33. With eight pairs it takes 117 with 256 bits and does not converge in 200 with 512 (222 with a higher limit). The energy equals that of the default start |
| `scf-neighbor-start-stretched-binary`, `-256`, `-512` (the same file) | Two stretched molecules, one primitive for each shell, from the core Hamiltonian. Water, H at (1.1, 0.01, 4.2) and (-1.2, 0.05, 4.35) bohr: with 30 pairs from the first step it ends $9.7\cdot10^{-4}$ hartree higher after 100 to 103 steps. NH2, UHF, at 3.8 and 3.95: with 30 it does not converge. Both must reach the energy of binary64, follow the rule at every step, and above the gate equal bit for bit a run with a looser threshold, which has eight pairs throughout. They take 24 and 46 steps in binary128, 28 and 55 with 256, 31 and 61 with 512 bits |

The condition numbers in the test of the largest order are eigenvalue ratios from a calculation with 200 digits, rounded up by at most 65 %. The limit of a coefficient is four times this ratio in units of $e$.

**Mutations.** 47 faults, one at a time in a scratch copy, GCC Release with all types; all are found.

| Faults | Found by |
| --- | --- |
| Largest order of the wide types 8, 10, 20, 29 or 31; 30 in binary64 or in all types; 7 in the binary types (8) | `scf-typed`, `scf-extrapolation`, both also with 512 bits where wide types are concerned; `scf-neighbor-start-*`, but 29 and 31 only by `pairs-512` |
| Gate removed, for the residual or for both numbers: 30 pairs from the first step (2) | `scf-typed`, `scf-mpfr-512`, all of `scf-neighbor-start-*`; in the `stretched` runs by the state itself |
| Gate for the threshold of the run removed (1) | `scf-typed`, `scf-mpfr-512`, `stretched` |
| Gate $2^{20}$ times as large or as small, twice as large; that of the energy threshold or of the own type in its place (5) | `scf-typed`, `scf-mpfr-512`, `scf-neighbor-start-*` |
| Each comparison reversed; one of the two enough; a value at the gate taken as below it, for each (5) | `scf-typed`, `scf-mpfr-512`; the last two by these alone |
| 30 pairs below the gate in the binary types, in the history alone; 7 or 9 pairs above the gate (3) | `scf-typed`; the first by it alone |
| After a rise only one pair leaves, or the history stays long; the energy threshold or the residual of the first step given to the rule (4) | `scf-typed`, `scf-mpfr-512` for the first two, by them alone; `scf-neighbor-start-*` for the others |
| History: full one pair early, eight pairs, one more than the extrapolation accepts; the second oldest pair evicted; all dropped when full; eviction not counted (6) | `scf-typed`, `scf-mpfr-512`, `scf-neighbor-start-*` |
| `extrapolate`: order one too large accepted, order not tested (2) | `scf-extrapolation` |
| `extrapolate`: condition not tested or its limit 1024 times as large; smallest eigenvalue left out; coefficients from the ninth on wrong by $2^{20}e$, or all 30 by $500e$; Gram elements beyond the sixteenth subdiagonal lost (6) | `scf-extrapolation`; both faults of the coefficients by it alone |
| Common scale: multiplied by the reciprocal, left out, 16 in its place, that of the newest error alone; two errors exchanged in the products (5) | `scf-typed`, `scf-mpfr-512` |

**Runs** after the last change of the code: all tests of `scf` and of the modules and programs that call it, selected by name (`scf*`, `cc-*`, `ci-*`, `rdm-*`, `mp2-*`, `posthf-*`, `correlated-gradient*`, `response-*`, `rohf-response*`, `optimize-*`, `optimization-*`, `frequencies-*`, the samples and the repository checks); no whole suite and no `regression:*`:

| Build | Passed / run |
| --- | ---: |
| GCC Debug with sanitizers, two types | 281/281 |
| Clang Release, two types | 281/281 |
| GCC Debug with sanitizers, all types | 488/488 |
| GCC Release, all types | 488/488 |

No test was skipped, and no compiler gave a warning. `test_scf`, `test_scf_extrapolation` and the binary runs of `test_neighbor_start` pass with the kernels Haswell, Zen, Sandybridge, Nehalem and Prescott in both Release builds, 35 runs. With sanitizers and run alone the new tests take at most 15 s, `pairs-512` 14.2 to 14.4 s in three runs.
`mp2-gradient-difference-nh2-512`, which had taken [31 to 32 s](mp2-gradients.md#part-c-tests), takes 20 s now.

<a id="diis-previous"></a>
### Previous against new programs

All programs built from `3f92b15` and from the changed code, GCC Release, one thread: every regression and sample input of M3 to M10 that runs an SCF, 175 inputs, those with an expected error included and the restart sample with its second run. The wide types: binary128 and 256 bits for M3 to M5 and for the later inputs with a stored reference of this type. Compared are the whole JSON output without version, times and data path, and all side-car files byte for byte.

| Type | Runs | Equal | Largest change of a total energy, hartree |
| --- | ---: | ---: | ---: |
| binary32 | 175 | 175 | 0 |
| binary64 | 175 | 175 | 0 |
| binary128 | 54 | 30 | 9.9e-32 |
| 256 bits | 53 | 29 | 5.5e-75 |
| 512 bits (M3 and M4) | 36 | 23 | 7.6e-152 |

- *Steps.* Three inputs take other numbers of steps: water in 6-31G 30, 65 and 128 before and 26, 34 and 44 now, in cc-pVDZ 33, 70 and 138 before and 29, 54 and 98 now, ethylene 23, 47 and 92 before and 17, 20 and 28 now, for the three wide types. The other changed runs take the same steps and differ in the last ones, where nine pairs or more are kept.
- *Parts of the energy* change more than the total, by up to 1.0e-24, 1.3e-57 and 3.1e-115 hartree, since they are of first order in the residual.
- *Stored references.* All 197 comparisons of the new outputs with the self references of their type pass, as do those of the old ones. No reference was made again.
- *Solver of `cc`.* It is the only other user of `extrapolate`. It keeps its limit of eight pairs in every type, and its test refuses nine. All runs of `mahoqc-cc` are among the equal ones, those in binary128 and with 256 bits too.

### Tests of M10, part C

Steps of the SCF at the default start with 512 bits and the thresholds of the energy differences, before and now: water 71 and 27, OH 24 to 25 and 24, NH2 with ROHF 73 and 27 (`mp2-gradient-difference-*`); NH2 with UHF in 6-31G 241 and 150 ($^2B_1$), 237 and 147 ($^2A_1$). NH2 with UHF no longer needs its own limit of 400 steps, which is removed; its six long tests pass with the default of 200. Of the other long tests one of each kind was run, all passed: `slopes` for OH (UHF, both nuclei, 67 to 68 steps), water (one nucleus, 68 to 69) and the cation of H4 (17), `charge` for OH and NH2, `separated` for H2 and H, `singular` for OH, all UHF but NH2 of `charge`.
The numbers recorded in [part C](mp2-gradients.md#part-c-table) belong to the state before and are not changed.

<a id="diis-higher-state"></a>
### A higher state from the default start

Not a matter of DIIS: the core Hamiltonian fills other orbitals at another geometry. OH with UHF in 6-31G, binary64, symmetry off, O at (0, 0.125, 0) and H at (0.3125, 0, $z$) bohr, run with `mahoqc-scf`:

| $z$ | Start | Energy, hartree | $\langle S^2\rangle$ | Steps |
| ---: | --- | ---: | ---: | ---: |
| 1.875 | core | -75.36172976150 | 0.75474 | 19 |
| 1.865 | core | -75.36205917652 | 0.75458 | 19 |
| 1.845 | core | -75.20911263671 | 0.75735 | 21 |
| 1.775 | core | -75.20687563658 | 0.75647 | 20 |
| 1.845 | core, species counts of 1.875 in $C_{2v}$ | -75.36259867879 | | 19 |
| 1.8366715, O moved too: the end of `mahoqc-optimize` from 1.875 | orbitals of the point before | -75.36317747502 | | 9 |
| The same geometry | core | -75.20777487490 | | 20 |

With symmetry on the first four energies are the same. The higher determinant has its beta hole in an orbital of species $a_1$ and not in one of the $\pi$ pair. In the runs of the study with OH near this geometry the number of pairs had no influence on the state; [elsewhere it has](#diis-gate). A `restart` cannot carry orbitals to another geometry; the manual [says so](../manual/mahoqc-scf.md#higher-state).

### What is not shown

- That $64e$ is enough for every matrix of order 31, and that 30 pairs are enough for every molecule: NH2 with UHF in 6-31G has more rotations than pairs and needs up to 183 steps. Molecules with more than 24 functions were not run with 512 bits.
- That the gate keeps the state in every case: below it a run is not always close to one solution, as the [exception](#diis-gate) shows. Other values of the gate were not tried.
- Second-order steps near the solution, which stay [deferred](../design/scf.md#reproducibility-and-deferred-work).
- A human review. The review and the judgement are those of AI agents. No other quantum chemistry program was opened or run.
