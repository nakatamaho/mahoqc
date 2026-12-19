# Verification plan for configuration interaction

M7 plan, reviewed and judged on 2026-12-19; awaiting owner approval. No
implementation exists and no result is recorded yet. It covers the
[derivation](../derivations/ci/ci.md), the [formulation](../formulation/ci/ci.md)
and the [design parts A–G](../design/ci.md#implementation-parts). Results and
failures are recorded separately for source fidelity, mathematical
correctness and implementation correctness, following the
[verification rules](README.md).

<a id="source-fidelity"></a>
## Source fidelity

The passages read while drafting and while fixing the review, with pages and
equation numbers, are in the [notes](../notes/ci/m7-ci-notes.md#sources-consulted).
The ten primary papers supplied by the owner on 2026-12-19 were read on page
images on the same day; see [below](#second-reading). Before
the exit of M7 a second reader, separate from the implementer, checks:

- MEST chapters 1, 2, 10, 11 and the cited passage of chapter 12 against
  [`DET-EQ-101`](../derivations/ci/ci.md#det-eq-101) to
  [`DAV-EQ-102`](../derivations/ci/ci.md#dav-eq-102), especially the string
  order and phases, the spin identity, the generalized Brillouin
  conditions, the inactive Fock matrix and energy, and the noninteracting
  model (CID versus CISD);
- Knowles and Handy (1989) against the [integral-file records](../formulation/ci/ci.md#ci-eq-007),
  the `MS2` remark of the [converter](../design/ci.md#integral-file-converter)
  and the [spin-averaged diagonal](../derivations/ci/ci.md#dav-eq-103);
- each primary paper against the step that cites it (done for the ten
  papers below by an AI reader; a human check remains open).

<a id="second-reading"></a>
### AI second reading of the primary papers (2026-12-19)

An AI second reader (Pi, Claude Opus 5.5), not a human reviewer, read
rendered page images of the ten papers listed in the
[notes](../notes/ci/m7-ci-notes.md#second-reading), with pages, targets and
verdicts. Result: qualified agreement for every attributed statement, with
these findings.

1. **Withdrawn statement.** The derivation said that CIS total energies are
   not size consistent. [Foresman et al. (1992)](../references/bibliography.md#foresman-1992),
   p. 138, and [Maurice and Head-Gordon (1995)](../references/bibliography.md#maurice-head-gordon-1995),
   pp. 361–362, state the opposite in the sense of excitation spectra of
   noninteracting molecules. The statement had no derivation and was
   withdrawn; [`CI-EQ-107`](../derivations/ci/ci.md#ci-eq-107) and the CISD
   statement are unchanged. Whether the class-sector CIS spaces have the
   property is open for the judge and the owner; no check below depends on
   it.
2. **ROHF CIS is not the CIS of Maurice and Head-Gordon.** Their restricted
   open-shell CIS keeps one spin-adapted function per closed-to-virtual
   pair and only the reference multiplicity; the MahoQC sector space
   contains it and is larger for every number of open orbitals, so its
   spin-$\mathcal S_{\mathrm{ref}}$ roots lie at or below theirs
   ([comparison](../derivations/ci/ci.md#ci-eq-110)). Their paper is not a
   source of the class-sector rule, which remains an owner decision with
   its MahoQC derivation. This supports the plan of the black-box comparison
   below not to compare ROHF CIS and CISD with other programs.
3. **Approximate versus exact averaging.** [Knowles and Handy (1984)](../references/bibliography.md#knowles-handy-1984),
   p. 317, approximate the spin-averaged diagonal with the largest exchange
   integral; [`DAV-EQ-103`](../derivations/ci/ci.md#dav-eq-103) is the exact
   average, compared with Knowles and Handy (1989) only.
4. **Conventions.** Condon's replacement rules carry a factor 2 for his
   pair sum and no explicit phase; Olsen et al. and Löwdin use flip and
   projector conventions that give the same relations as
   [`SPN-EQ-106`](../derivations/ci/ci.md#spn-eq-106) and
   [`SPN-EQ-105`](../derivations/ci/ci.md#spn-eq-105).
5. **Not in the papers.** The spin projection of Davidson corrections,
   the guard, the shift and the start-vector rule; the normal-ordered
   same-spin action; the stage ordering of the projector; the class-sector
   spaces; full-group labels. These rest on the MahoQC derivation alone.

Caveats: an AI reading of scans can misread small print; equations were
checked against MahoQC by reasoning, not by symbolic transcription; pages
read only through the text layer are marked in the notes.

The angular-momentum route ([`CI-EQ-112`](../derivations/ci/ci.md#ci-eq-112)
to [`CI-EQ-119`](../derivations/ci/ci.md#ci-eq-119)) rests on the M4
formulation and on general properties of the rotation group, not on a
quantum-chemistry source; its evidence is mathematical (below).

<a id="mathematical-checks"></a>
## Mathematical checks

A symbolic script `tools/symbolic/verify_ci.py` (parts A and E) states for
each check its source and target equation IDs and assumptions, uses exact
arithmetic (SymPy symbols for integrals, rational numbers otherwise) and
requires differences to vanish exactly. Exhaustive finite enumerations are
labelled as such and are not called proofs of the general case. Every
registered symbolic or exhaustive check finishes within about 30 s in a
Debug build with sanitizers; larger enumerations (for example the counts
for many open shells or strings of more orbitals) are labelled `long`.

| Transformation | Independent check |
| --- | --- |
| DET-TR-001: [`DET-EQ-101`](../derivations/ci/ci.md#det-eq-101) to [`DET-EQ-104`](../derivations/ci/ci.md#det-eq-104) | Exhaustive: every string of up to eight orbitals and every replacement, phase from the operator product against the interval count. |
| DET-TR-002: spin-orbital Hamiltonian to [`DET-EQ-102`](../derivations/ci/ci.md#det-eq-102) and [`DET-EQ-105`](../derivations/ci/ci.md#det-eq-105) | Symbolic integrals with the real eightfold equalities imposed; operator matrices in Fock spaces of up to four orbitals, compared entry by entry; the normal-ordered same-spin line separately. |
| DET-TR-003: [`DET-EQ-103`](../derivations/ci/ci.md#det-eq-103) and [`DET-EQ-106`](../derivations/ci/ci.md#det-eq-106) | Determinant rules against the operator matrices of DET-TR-002, including signs. |
| SPN-TR-001: [`SPN-EQ-101`](../derivations/ci/ci.md#spn-eq-101) | Operator identity in all projection sectors of up to five orbitals. |
| SPN-TR-002: [`SPN-EQ-103`](../derivations/ci/ci.md#spn-eq-103) and [`SPN-EQ-105`](../derivations/ci/ci.md#spn-eq-105) | Exhaustive counts for up to eight open shells in the default run (ten as `long`); exact projector idempotence, rank and the stage bound on rational eigen-decompositions. |
| SPN-TR-003: [`SPN-EQ-106`](../derivations/ci/ci.md#spn-eq-106) | Exact eigenvectors of small rational Hamiltonians with nondegenerate spectra. |
| CI-TR-001: [`CI-EQ-101`](../derivations/ci/ci.md#ci-eq-101) | Full-space operator restricted to filled inactive orbitals against the folded active operator, symbolic integrals. |
| CI-TR-002: [`CI-EQ-102`](../derivations/ci/ci.md#ci-eq-102) and [`CI-EQ-103`](../derivations/ci/ci.md#ci-eq-103) | Class number operators under exact rational orthogonal (Cayley) rotations; the level identity by enumeration. |
| CI-TR-003: [`CI-EQ-104`](../derivations/ci/ci.md#ci-eq-104) and [`CI-EQ-105`](../derivations/ci/ci.md#ci-eq-105) | Energy derivative of a rotated determinant against the Fock combinations; spin-adapted blocks against determinant blocks. |
| CI-TR-004: [`CI-EQ-106`](../derivations/ci/ci.md#ci-eq-106) and [`CI-EQ-107`](../derivations/ci/ci.md#ci-eq-107) | Symbolic two-orbital cases; characteristic polynomial of the CISD block for one to three copies. |
| CI-TR-005: [`CI-EQ-109`](../derivations/ci/ci.md#ci-eq-109) and [`CI-EQ-110`](../derivations/ci/ci.md#ci-eq-110) | Exhaustive: spin content of the sector $L=0$ for one to six open orbitals and every projection against the closed sum; the sector $L=1$ at $\mathcal M_S=\mathcal S_{\mathrm{ref}}$ equals the rank-one determinants plus exactly the sets (a) and (b), and its size the closed count, for every $(n_{\mathrm C},k,n_{\mathrm V})$ with entries up to three; RHF sectors equal rank truncation. |
| CI-TR-006: [`CI-EQ-111`](../derivations/ci/ci.md#ci-eq-111) | Exact rational commuting pairs with a repeated value of $\hat O$ and distinct energies inside it: for several rational rotations of the basis of each repeated $\hat O$ eigenspace the grouped Rayleigh–Ritz energies are exact, while the diagonal after the $\hat O$ rotation alone is not. |
| CI-TR-007: [`CI-EQ-112`](../derivations/ci/ci.md#ci-eq-112) and [`CI-EQ-113`](../derivations/ci/ci.md#ci-eq-113) | The derivative at zero angle of the exact shell action $(Q_{\theta}^T\mathbf y)^{\mathbf a}$ for p, d and f shells and all three axes against the integer formula; $S\dot T_k$ antisymmetric with the exact one-centre Cartesian overlap of a shell (symbolic exponent); the spherical relation with the M2 transformation. |
| CI-TR-008: [`CI-EQ-114`](../derivations/ci/ci.md#ci-eq-114) | $\sum_kA_k^2=-\ell(\ell+1)I$ on the M2 real spherical harmonics for $\ell\le3$, and on Cartesian d and f shells the eigenvalues $-\ell(\ell+1)$ and those of the lower-degree traces; $A_z^2=-a^2I$ on cosine and sine rows of frequency $a\le4$; $W^TJW=\det(W)J$ for rational orthogonal $W$. |
| CI-TR-009: [`CI-EQ-115`](../derivations/ci/ci.md#ci-eq-115) and [`CI-EQ-116`](../derivations/ci/ci.md#ci-eq-116) | Operator identities on Fock spaces of up to four orbitals: the commutators with $\hat E_{pq}$, $\hat{\mathcal S}_{\pm}$, $\hat{\mathcal S}_z$ and the class number operators; the characters $s_is_j$ of $\Gamma(R_k)$ on the eight frame signs. |
| CI-TR-010: [`CI-EQ-117`](../derivations/ci/ci.md#ci-eq-117) to [`CI-EQ-119`](../derivations/ci/ci.md#ci-eq-119) | Spectra of $-\hat A_z^2$ and $-\sum_k\hat A_k^2$ on p and $\pi$ model spaces (integers as stated); the second-order identity as a polynomial identity in $\cos\phi$, $\sin\phi$; the D2 multiplicities for $\mathcal L\le8$ by direct character sums. |
| DAV-TR-001: [`DAV-EQ-101`](../derivations/ci/ci.md#dav-eq-101) and [`DAV-EQ-103`](../derivations/ci/ci.md#dav-eq-103) | Temple-type inequality as a polynomial identity in the weights; exact average over spin assignments. |

<a id="independent-oracles"></a>
## Independent determinant verifier

`tools/reference/ci-oracle.py` (part A) is the small independent verifier
required by the owner. It does not use strings, groups, replacement tables,
the normal-ordered form, the determinant-rule case analysis, the spin
projector product or any production code.

1. Enumerate determinants as sets of spin orbitals in the global order of
   [`DET-EQ-101`](../derivations/ci/ci.md#det-eq-101); select a model by
   counting class electrons directly from the spin orbitals.
2. Build the dense Hamiltonian by applying the second-quantized spin-orbital
   operator term by term with signed creation and annihilation on bit
   patterns, not by the case analysis of
   [`DET-EQ-103`](../derivations/ci/ci.md#det-eq-103); build
   $\hat{\mathcal S}^2$ from $\hat{\mathcal S}_x^2+\hat{\mathcal S}_y^2+\hat{\mathcal S}_z^2$
   applied by explicit operator actions, not from [`SPN-EQ-001`](../formulation/ci/ci.md#spn-eq-001),
   and the generators $\hat A_k$ from their one-body matrices in the same way.
3. Its integrals are either synthetic (random rationals with the real
   symmetries, or the symmetric models below) or the MO integrals that
   production writes in the `ci_integrals` side-car, read back exactly; no
   high-precision SCF is needed. Exact rationals are used up to a few tens of
   determinants (characteristic polynomials and exact joint
   eigenspaces), `mpmath` up to about 300 determinants (dense symmetric
   eigensolver at the stated precision); spin and angular momentum are
   resolved in the joint eigenbasis.
4. Registered tests use only the Python standard library, SymPy and
   `mpmath`, following the current policy for reference generators; NumPy is
   not used in registered tests.
5. Record input, precision, provenance and a regeneration command for every
   fixture, as for the [M6 oracle](mp2.md).

The verifier is a few hundred lines; it is not a second production solver.

<a id="analytic-cases"></a>
## Analytic cases

- One electron in any space: full CI equals the lowest eigenvalue of
  $F^{\mathcal I}$ plus $E_{\mathrm{core}}$; zero active electrons give
  $E_{\mathrm{core}}$.
- Minimal-basis H2 at several distances: the two-by-two block and the
  singlet and triplet CIS energies of [`CI-EQ-106`](../derivations/ci/ci.md#ci-eq-106)
  from the MO integrals, for every scalar type.
- Two-electron systems: CISD equals full CI for every root and spin.
- CASCI with all orbitals active and no inactive orbitals equals full CI;
  CASCI with the frozen-core inactive set equals full CI with that frozen
  core; full CI with a frozen core equals the full-space calculation with
  inactive occupations fixed ([`CI-EQ-101`](../derivations/ci/ci.md#ci-eq-101)).
- RHF CIS against the linear-response identity: eigenvalues of
  $A^{(1)}$ and $A^{(3)}$ of [`CI-EQ-105`](../derivations/ci/ci.md#ci-eq-105),
  built directly from MO integrals without determinants, equal the singlet
  and triplet CIS excitation energies.
- RHF Brillouin decoupling: in CISD the reference couples to no single;
  for ROHF the couplings obey [`CI-EQ-104`](../derivations/ci/ci.md#ci-eq-104).
- Noninteracting copies: CISD correlation of one to four copies follows
  [`CI-EQ-107`](../derivations/ci/ci.md#ci-eq-107); full CI and CASCI with
  direct-sum active spaces are additive. This shows size inconsistency of
  truncated CI as an expected property, not a defect.
- ROHF CIS for a spin below the reference spin: with a triplet-type class
  structure (one closed, two open, two virtual orbitals) the singlet roots
  of $L\le1$ include the open-shell rearrangements of $L=0$, and the triplet
  roots equal those of $L=1$ ([`CI-EQ-004`](../formulation/ci/ci.md#ci-eq-004),
  [`CI-EQ-109`](../derivations/ci/ci.md#ci-eq-109)).

## Invariances and spin checks

- Orbital rotations: exact orthogonal rotations within the active space
  leave CASCI and full CI energies unchanged; rotations within each class
  (closed, open, virtual) leave CIS and CISD unchanged, including for ROHF
  and for $\mathcal S<\mathcal S_{\mathrm{ref}}$; a rotation between classes
  changes the truncated energies and is a negative control. Rotations are
  applied to the integrals at the library interface.
- Symmetry: the same calculation with symmetry on (all labels) and off
  gives the same multiset of energies; block dimensions add up to the
  unblocked dimension.
- Projections: every $\mathcal M_S$ with $|\mathcal M_S|\le\mathcal S$ gives the
  same energies for the same model ([`SPN-EQ-104`](../derivations/ci/ci.md#spn-eq-104));
  $\mathcal M_S$ and $-\mathcal M_S$ are compared as well.
- Spin: every reported root passes [`SPN-EQ-004`](../formulation/ci/ci.md#spn-eq-004);
  the counts of [`SPN-EQ-002`](../formulation/ci/ci.md#spn-eq-002) equal the
  verifier's spin-resolved counts; a deliberately contaminated start vector
  is purified by the projector; a case with an accidental singlet–triplet
  degeneracy (stretched H2) exercises [`CI-EQ-006`](../formulation/ci/ci.md#ci-eq-006).
- Joint cluster resolution (part C, library level): a commuting symmetric
  pair $H$, $\hat{\mathcal S}^2$ of dimension about twelve with two spin-0 roots
  split by $2\times10^{-6}$ hartree and one spin-1 root between them, all
  inside $\delta_{\mathrm c}$ at $|E|\approx76$ hartree in binary64. The
  resolved energies agree with the exact ones to rounding for many random
  bases of the cluster, while the rule that only rotates by
  $\hat{\mathcal S}^2$ errs by up to half the splitting; the test records both.
- Zero projection: [`SPN-EQ-106`](../derivations/ci/ci.md#spn-eq-106) holds
  for RHF closed-shell full CI and CISD roots.
- Solvers: Davidson and dense agree for the same blocks within the
  tolerance below; Davidson with a single root and with several roots agree
  on the common roots; the shifted Davidson operator gives the same roots as
  the unshifted one in binary64 and is measured in binary32.

<a id="angular-momentum-checks"></a>
## Angular-momentum labels

Test models with exact symmetry are built in the verifier itself: the
generators come from rotated real harmonics written there (rotation of the
real p functions, of a $\pi$ pair, of real d functions), not from production,
and the integrals are rotation-invariant by construction (for a p shell the
isotropic form $(pq|rs)=a\delta_{pq}\delta_{rs}+b(\delta_{pr}\delta_{qs}+\delta_{ps}\delta_{qr})$,
for a $\pi$ pair the axially invariant form). Checks:

- $[\hat A_k,\hat H]=0$ and $[\hat A_k,\hat{\mathcal S}^2]=0$ exactly on these
  models, and $\hat A_k$ anti-Hermitian;
- $p^2$ at $\mathcal M_S=0$ gives ³P, ¹D and ¹S with $\mathcal L(\mathcal L+1)=2,6,0$;
  $\pi^2$ gives ³Σ−, ¹Δ and ¹Σ+ with $\Lambda^2=0,4,0$ and mirror characters
  $-1$ and $+1$ for the Σ states; $p^3$ gives a quartet with $\mathcal L=0$ and
  odd parity (`S_u`), and doublets with $\mathcal L=2$ and $1$;
- the two components of a Π or Δ state lie in different blocks of
  $\mathcal H$ with equal energies and equal $\Lambda^2$, and $\hat A_z$ maps one
  onto the other;
- production `apply_one_body` and $v$ agree with the verifier on these models
  and on random antisymmetric one-body matrices between different label
  blocks;
- integer recovery: values inside $\tau_{\mathrm{ang}}$ give the integer, a
  value perturbed beyond it gives a null label with the value reported, an
  inconsistent label (for example $\mathcal L=1$ assigned to a totally
  symmetric root) gives `numerical_failure`; a cluster cut by the last
  computed root gives null labels;
- applicability: a descended reference (²Π radical, open-p-shell atom), a
  requested subgroup and symmetry off give `angular_momentum: null`;
- the generator checks of [`CI-EQ-009`](../formulation/ci/ci.md#ci-eq-009)
  fail with `numerical_failure` for a deliberately corrupted level.

The measured values, $\tau_{\mathrm{ang}}$ and the generator allowance are
recorded per type in part E.

## Precision and tolerances

Comparisons of production results with the verifier are made at identical
rounded inputs (the same integrals in the working type), so that only the
CI arithmetic is tested. The planned tolerance for an energy is
$c\,e\,(|E_{\mathrm{core}}|+\|H\|_1)$ for the dense path and
$\tau_r^2/\delta+c\,e\,\|H\|_1$ for Davidson, with $\delta$ the measured gap
to the next root of the same spin and $c$ fixed before the part C runs from
the observed spread of the binary64 and binary128 results on the same
inputs. The tolerance for $\langle\hat{\mathcal S}^2\rangle$ is
$\tau_{\mathcal S^2}$ and for the angular values $\tau_{\mathrm{ang}}$. Tolerances
are not widened to absorb a disagreement; a failure is reduced to a minimal
case and investigated through the formulation. Every scalar type runs the
small cases; binary32 runs the dense path and the shifted Davidson path and
its results are reported as measured.

## Regression cases

Cases under `regressions/M000007/`, spherical STO-3G unless stated, binary64
unless stated, with self references as change detectors only
([harness rules](../design/regression-harness.md)). The case list was
settled in review on 2026-12-19; each case is checked before it is fixed,
in particular that the reference keeps the full group where labels are
expected.

| Case | Content |
| --- | --- |
| `ci-fci-h2` | H2 full CI, two roots of the totally symmetric label; analytic comparison; labels `sigma_g+` |
| `ci-cis-h2` | H2 CIS singlet and triplet ($\mathcal M_S=1$) |
| `ci-fci-water` | Water full CI, frozen core 0 and 1, symmetry on and off |
| `ci-cisd-water` | Water CISD, frozen core 1, two roots |
| `ci-cis-water` | Water CIS singlets and triplets with the default `species` (`"all"`) |
| `ci-casci-water` | Water CASCI(4,4) with `write_integrals` |
| `ci-davidson` | Water full CI with symmetry on and `ci.solver: davidson` forced on a block below the dense limit; the verification record requires agreement with the dense result of `ci-fci-water` within the Davidson tolerance |
| `ci-ohrohf` | OH doublet ROHF (one open shell; M4 descends to C2v, so `angular_momentum` is null) CIS and CISD, $\mathcal M_S=\pm1/2$ |
| `ci-o2-rohf` | O2 triplet ROHF, frozen core 2: CIS triplets, CIS singlets (the sector $L=0$ states of the owner decision on ROHF spaces), CISD triplet; `results.ci.space` echoed |
| `ci-fci-o2` | O2 full CI with frozen core 2, triplet at $\mathcal M_S=1$ and 0 and singlet roots; labels `sigma_g-`, `delta_g`, `sigma_g+` |
| `ci-fci-carbon` | Carbon atom full CI, frozen core 1, from a high-spin (quintet) ROHF reference whose filling keeps O(3); triplet and singlet roots labelled `P_g`, `D_g`, `S_g`; D2h blocking with degenerate components in different blocks |
| `ci-fci-nitrogen` | Nitrogen atom, quartet ROHF reference (whole-multiplet filling, O(3) kept), full CI with frozen core 1, quartet ground state `S_u` |
| `ci-cis-ammonia` | Ammonia CIS with `species: "all"`: C3v parent, Cs blocking; nondegenerate roots labelled by the restriction rule, E roots null |
| `ci-precision` | Water full CI with symmetry on in binary32, binary128 and MPFR-256, timings recorded |
| `ci-errors` | UHF refused, explicit label with too many roots, bad projection parity, memory limit, split frozen level |
| `ci-fcidump` | Converter output for the water CASCI case, compared byte for byte |

## Samples

`samples/M000007/` holds water CISD, water CIS with all labels, water
CASCI(4,4), water full CI, OH ROHF CISD, O2 full CI with labels and a
converter example, each with the input and a short description and no
reference values.

## Integral-file round trip

A test-only Python reader, written from [`CI-EQ-007`](../formulation/ci/ci.md#ci-eq-007)
and the paper, parses the header and records of `mahoqc-fcidump` output,
rebuilds the full arrays through the eightfold equalities, and compares
them with the `ci_integrals` side-cars of the same run within the
decimal round-trip bound. The verifier then computes full CI from the
parsed file and compares with `mahoqc-ci`. Checks: every unique nonzero
value appears exactly once, no forbidden record appears, codes multiply by
exclusive or, `NELEC`, `MS2` ($N^{\mathcal A}_{\alpha}-N^{\mathcal A}_{\beta}$) and
`ISYM` agree with the run.

## Black-box comparison with PySCF (plan)

Only the documented user interface of PySCF is used, as in M2–M6; no source
or internals are read. The version is recorded. Planned comparisons on
matched geometry, basis (spherical STO-3G), retained space and converged
references: full CI for RHF and ROHF references (orbital invariant),
RHF CISD, RHF CIS singlets and triplets through the Tamm–Dancoff interface,
RHF CASCI, and full CI from the converter's file read by PySCF's documented
integral-file reader, which is also the acceptance test of the `&FCI ... /`
header. ROHF CIS and CISD are not compared, because the class-sector spaces
of [`CI-EQ-004`](../formulation/ci/ci.md#ci-eq-004) are larger than the
determinant ROHF spaces of other programs. The agreement limits are set
before the runs from the matched SCF energy differences and both
convergence thresholds, recorded with justification, and not relaxed
afterwards. External agreement is a cross-check, not verification of the
formulation.

## Implementation acceptance

The acceptance of each part is in the [design](../design/ci.md#implementation-parts).
Each part records its measurements here, keeps the default test run within
the [run-time budget](README.md#test-run-time) and labels longer checks
`long`.
