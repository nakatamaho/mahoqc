# Verification of configuration interaction

M7 plan reviewed and judged on 2026-12-19. The owner accepted
M7 on 2026-12-23. Part A
is implemented and its results are recorded in
[part A results](#part-a-results); see also [part B results](#part-b-results).
See [part C results](#part-c-results) for the solvers and
[part D results](#part-d-results) for reference orbitals. See
[part E results](#part-e-results) for labels and [part F results](#part-f-results)
for the executables. Part G adds the [regressions](#regression-cases),
[samples](#samples) and [external comparison](#external-ci).
This record covers the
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
images on the same day; see [below](#second-reading).

**Separate reading, 2026-12-22.** An independent AI second reader (Pi,
OpenAI GPT-6.3 Astra), not a human reviewer, checked rendered page images
of the cited passages of MEST (chapters 1, 2, 10–12) and Knowles and Handy
(1989). MEST gives the inactive matrix on p. 622 and energy on p. 623.
Its generalized stationarity is spin summed; the [high-spin specialization](../derivations/ci/ci.md#ci-eq-104)
allows individual closed–virtual couplings. Its (11.3.13) is CID; local
parity and fragment-number conservation extend it to the [reference-connected
CISD branch](../derivations/ci/ci.md#ci-eq-107) only. Knowles and Handy's
exchange average agrees at maximal projection and `MS2` means twice the
spin. General fixed projection and the absent open-pair term for $k<2$
are [local](../derivations/ci/ci.md#dav-eq-103), as is writing twice the
projection. The core Fock example does not specify the separate scalar's
[decomposition or nuclear contribution](../formulation/ci/ci.md#ci-eq-002).

The [follow-up reading](../notes/ci/m7-ci-notes.md#interface-reading)
superseded the initial record-layout reservation: **ACCEPT**, no record-format
discrepancy. The owner's
[authorization](../../SOURCE_INDEPENDENCE.md#interface-specifications-maintained-as-source)
covered only printed interface facts on pp. 80–81 §3.3, the program listing on p. 81
included; no code was copied, and the writer predates this reading. The `FCI` namelist, value-first fields,
chemist pairs, third- then first-index tests, zero patterns, EOF termination
and permission to omit permutation duplicates and zeros agree with
[`CI-EQ-007`](../formulation/ci/ci.md#ci-eq-007) and the [writer](../../apps/fcidump/main.cpp).
Scalar last and retention of symmetry-allowed zeros are writer choices.
This static check is separate from implementation and [interoperability](#external-ci).
A human reading remains open.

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
   average, compared with Knowles and Handy (1989) at maximal projection only.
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

A symbolic script `tools/symbolic/verify_ci.py` states for
each check its source and target equation IDs and assumptions, uses exact
arithmetic (SymPy symbols for integrals, rational numbers otherwise) and
requires differences to vanish exactly. Exhaustive finite enumerations are
labelled as such and are not called proofs of the general case. Every
registered symbolic or exhaustive check finishes within about 30 s in a
Debug build with sanitizers; larger enumerations (for example the counts
for many open shells or strings of more orbitals) are labelled `long`. Part A holds every transformation below except CI-TR-007 to
CI-TR-010, which part E adds in [a separate script](../../tools/symbolic/verify_ci_angular.py).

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
- Noninteracting copies: reference-connected CISD correlation of one to
  four copies follows [`CI-EQ-107`](../derivations/ci/ci.md#ci-eq-107);
  nonadditivity for multiple copies with nonzero coupling is expected.
  The separated neutral product has additive energy in full CI and in
  CASCI with compatible direct-sum active spaces.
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
- integer recovery on angular eigenvectors: values inside $\tau_{\mathrm{ang}}$ give the integer, a
  value perturbed beyond it gives a null label with the value reported, an
  inconsistent label (for example $\mathcal L=1$ assigned to a totally
  symmetric root) gives `numerical_failure`; a nonsingleton cluster cut by the last
  computed root gives null labels;
- applicability: a descended reference (²Π radical, open-p-shell atom), a
  requested subgroup and symmetry off give `angular_momentum: null`;
- the generator checks of [`CI-EQ-009`](../formulation/ci/ci.md#ci-eq-009)
  fail with `numerical_failure` for a deliberately corrupted level.

Additional acceptance plan:

- For two p copies, a radial overlap of one half gives metric eigenvalues
  $1\pm1/2$. Normalize the sum and difference in that metric; both must
  reproduce the signed Cartesian rotations with no interlevel terms. Check
  incomplete replacement coverage in each direction and a complete control.
  Split the double occupations of a linear pair within one cluster but by
  more than twice the Hamiltonian residual limit: the original solve must
  pass and the angular rotation must fail its renewed Hamiltonian check.
- Angular gate, clarified in implementation (M7 part E) (owner decision
  2026-12-22, E-04): measure full residuals separately from value errors
  for both paths and all types. Check the inclusive limit, an isolated
  one-root delta and a flat spherical d pair. The symmetric square has
  only even degrees 0, 2, 4; [`CI-EQ-119`](../derivations/ci/ci.md#ci-eq-119)
  gives 1, 2, 3 totally symmetric components. A real doubly occupied d
  orbital has zero mean generator on each electron, so the squared value
  is twice six, not evidence for F. Require null number and name for that
  singleton and the complete even spectrum for six roots.
- Finite coverage, clarified in implementation (M7 part E) (owner decision
  2026-12-22, E-05): cap the D3h triangle at one root per code, omitting
  one E′ partner. Require null for the other partner and preserve the lower
  A1′ only with sufficient evidence. Check actual solver bounds, complete
  and empty blocks, missing evidence, strict equality versus beyond, and
  decomposition after restoring the partner.

The measured values, $\tau_{\mathrm{ang}}$ and the generator allowance are
recorded per type in part E.

<a id="precision-and-tolerances"></a>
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
small cases; binary32 runs the dense and Davidson paths, both shifted (dense
since the [backend fix](#dense-backend-fix)), and its results are reported as
measured.

<a id="regression-cases"></a>
## Regression cases

The [M7 cases](../../regressions/M000007/README.md) use spherical STO-3G,
binary64 unless stated. Each row is a family: separate inputs for each
spin, projection, freeze, symmetry setting or refusal (33 directories,
36 case/type pairs). Self references from clean `a1a1459` are change
detectors only ([harness rules](../design/regression-harness.md)).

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

### Part G preflight (2026-12-22)

Checked each input with the clean GCC Release producer before archiving
its output. All energies below are in hartree.

- H2 kept Dinfh. Both even states were `sigma_g+` and passed the independent
  [two-state check](../../tools/mahoqc_regression/ci_checks.py) against
  [CI-EQ-106](../derivations/ci/ci.md#ci-eq-106). Both CIS roots were `sigma_u+`.
- C2v water: dense full CI −75.01315481210304 (133 determinants in the
  block); Davidson −75.01315481210298 in 14 iterations, difference below
  the $4.80\times10^{-12}$ Ritz change limit. Switching off symmetry changed
  either frozen-core choice by at most $1.1\times10^{-13}$. CIS returned
  ten roots per spin. OH descended to C2v with null angular data at both
  projections. Ammonia kept C3v with Cs blocks: five named singlets and
  ten unnamed components of E pairs.
- Automatic O2 core filling split `pi_g` in beta and descended to D2h.
  Fixed whole-level counts as in the [M4 example](../../samples/M000004/sym-rohf-oxygen-counts/README.md)
  kept Dinfh, including in the split-cut refusal. Both triplet projections
  gave `sigma_g-` within $1.3\times10^{-13}$ of each other. Singlets
  included `delta_g` and `sigma_g+`; ROHF CIS admitted levels 0 and 1
  for singlets. Both atoms kept O(3) with D2h blocks. The carbon ground
  triplet and lowest two singlet terms gave `P_g`, `D_g`, `S_g`;
  nitrogen gave `S_u`.
- <a id="contraction-range-guard"></a>Axis-aligned water in binary32 hit the documented contraction range
  guard of that time (slot 2, column 4, AO 3; a lost product, accepted [since 2026-12-27](mp2.md#m6-range)). No threshold or code changed. For the
  cross-precision case use the [same geometry rigidly rotated](../../regressions/molecules/water-rotated.provenance.json)
  in **all** types. C2v and the 133-determinant block survived. Preflight
  wall seconds including HF in binary32/64/128 and MPFR-256 respectively:
  0.127, 0.100, 0.912, 2.863. The first energy was −75.01314, the last
  two agreed through −75.01315481210298102345435569659. This Release preflight alone
  did not suggest a `long` check; it did not establish default-run timing
  in every configuration (see [review timings](#part-g-fix)).
- The five refusals are hand-written `expected_errors`, without self
  references. In scratch copies the runner accepted unchanged H2 and
  converter controls, then rejected each individual change: total energy,
  full label, spin squared, angular value, space levels, group, active
  count or a single byte of the archived file. These controls exercised
  the runner with saved results, not additional solves.

<a id="samples"></a>
## Samples

[Seven examples](../../samples/M000007/README.md) cover water CISD, water CIS with all labels, water
CASCI(4,4), water full CI, OH ROHF CISD, O2 full CI with labels and a
converter example, each with the input and a short description and no
reference values.

<a id="integral-file-round-trip"></a>
## Integral-file round trip

The [test-only Python reader](../../apps/ci/tests/roundtrip.py), written from [`CI-EQ-007`](../formulation/ci/ci.md#ci-eq-007)
and the paper, parses the header and records of `mahoqc-fcidump` output,
rebuilds the full arrays through the eightfold equalities, and compares
them with the `ci_integrals` side-cars of the same run within the
decimal round-trip bound. The verifier then computes full CI from the
parsed file and compares with `mahoqc-ci`. Checks: every unique nonzero
value appears exactly once, no forbidden record appears, codes multiply by
exclusive or, `NELEC`, `MS2` ($N^{\mathcal A}_{\alpha}-N^{\mathcal A}_{\beta}$) and
`ISYM` agree with the run. See [part F measurements](#part-f-results)
and [review fixes](#part-f-review) for exact allowed-value recovery and
independent energy brackets. Separately, `ci-fcidump` re-exports fixed
water CASCI arrays to avoid treating HF rounding or sign changes as format
changes. Its 912 bytes (SHA-256 `85395f9e5a47f6825cdc7f1ad6318fc7b1fa2727e8cb011620057cca2881c200`)
are compared directly, including the namelist and final newline.

<a id="external-ci"></a>
## Black-box comparison with PySCF

**Limits fixed before execution, 2026-12-22.** Use the M6 matched-branch
[absolute gates](mp2.md#external-mp2): $10^{-8}$ hartree for HF and each
CI total or CIS excitation, $10^{-7}$ for each occupied or inactive
projector distance in the overlap metric. Require the full AO rank and
agreement of both mapped overlap and kinetic matrices to $10^{-10}$ of
their respective largest magnitudes. These are small binary64 STO-3G
systems. The energy allowance includes the actual HF offset (also gated
separately), orbital relaxation and integral rounding: it exceeds 100
times the sum of MahoQC HF and CI gradient/residual limits (each
$1.46\times10^{-11}$), external HF gradient ($10^{-11}$), TDA residual
($10^{-11}$) and iterative energy thresholds (external HF $10^{-14}$,
CI $10^{-13}$; native energy changes $4.81\times10^{-12}$ or less).
This is an empirical comparison budget, not a forward-error theorem.
For the exported (4,4) Hamiltonian there is no HF mismatch: require
$10^{-10}$ hartree, about seven native residual limits. No relaxation
on failure.

**Target checks added at review.** Use the [input defaults](../manual/mahoqc-ci.md#input)
for method (required), multiplicity and projection, not the native answer.
Check these three fields before matching HF. The reference stays RHF for
both water CIS targets. Require ten native excitations per spectrum (five
occupied times two virtual; `all` with `roots` per label), two native CISD
roots before comparing just the first total, and one native root for each
FCI and CASCI run. Apply the [spin check](../design/regression-harness.md#ci-spin-check)
to every native root with the requested target and the independent
[binary64 budget](../design/ci.md#thresholds) $8\sqrt{2^{-52}}$, not a
reported threshold. Require external convergence and counts for each
comparison. The lowest external fixed-projection energies without explicit
total-spin or spatial selection assume the matching native ground branch;
agreement cannot establish the external spin or label.

Run [compare-ci.py](../../tools/blackbox/compare-ci.py) offline with
`<pyscf-venv>/bin/python -I tools/blackbox/compare-ci.py <build>/bin`.
PySCF 2.15.1, NumPy 2.5.5; clean GCC Release `a1a1459`, CODATA2022,
binary64, one thread. Checked public calls in the API documentation for
[GTO](https://pyscf.org/pyscf_api_docs/pyscf.gto.html),
[basis parsing](https://pyscf.org/pyscf_api_docs/pyscf.gto.basis.html),
[SCF](https://pyscf.org/pyscf_api_docs/pyscf.scf.html),
[FCI](https://pyscf.org/pyscf_api_docs/pyscf.fci.html),
[CISD](https://pyscf.org/pyscf_api_docs/pyscf.ci.html),
[CASCI](https://pyscf.org/pyscf_api_docs/pyscf.mcscf.html),
[TDA](https://pyscf.org/pyscf_api_docs/pyscf.tdscf.html) and
[FCIDUMP](https://pyscf.org/pyscf_api_docs/pyscf.tools.html), and the
[CI](https://pyscf.org/user/ci.html), [active-space](https://pyscf.org/user/mcscf.html)
and [excited-state](https://pyscf.org/user/tddft.html) guides. No external
source or internals were inspected.

Inputs below are [M7 regression inputs](../../regressions/M000007/README.md),
except that both ROHF full-CI comparisons remove the freeze. Use the
native projected bohr positions verbatim (`atom_coords` equality checked),
MahoQC's spherical STO-3G primitives via `gto.basis.parse` and `gto.M`,
external symmetry off, the [M2 AO map](../../tools/blackbox/compare-integrals.py)
and all 7, 5 and 10 functions for water, N and O2. Maximum absolute
`intor` differences over all runs were 5.56e-16 (overlap) and 1.07e-14
(kinetic, hartree), rounded up. `scf.RHF` or `scf.ROHF`, `direct_scf=False`,
`chkfile=None`, 200 cycles maximum, core guess except for O2 where
`kernel(dm0=...)` starts on the selected triplet using the mapped total
density. Occupied projectors from `mo_coeff` and `mo_occ` differed by at
most 1.65e-12, inactive projectors by 8.40e-15 (one frozen pair) and
5.98e-13 (three inactive pairs). All solves reported convergence.

Raw signed differences, MahoQC minus PySCF, in hartree. `fci.FCI` and
`ci.CISD` compare the ground total, `mcscf.CASCI` the lowest (4,4) total.
`tools.fcidump.read` accepted the unchanged `&FCI ... /` header and
`fci.direct_spin1.FCI` used its `H1`, `H2`, `NORB`, `NELEC` and `ECORE`.

| Input | HF difference | PySCF total | CI difference |
| --- | ---: | ---: | ---: |
| `ci-fci-water` | −2.2737367544323206e-13 | −75.01315481210273 | −3.126388037344441e-13 |
| `ci-fci-nitrogen` | −3.552713678800501e-14 | −53.719010187353256 | −4.263256414560601e-14 |
| `ci-fci-o2` | 4.547473508864641e-13 | −147.74388119432425 | 5.684341886080801e-13 |
| `ci-cisd-water` | −2.2737367544323206e-13 | −75.01236192728047 | −2.1316282072803006e-13 |
| `ci-casci-water` | −2.2737367544323206e-13 | −74.97080975184016 | −2.2737367544323206e-13 |
| Same CASCI via file | — | −74.97080975184036 | −2.842170943040401e-14 |

`ci-cis-water` and `ci-cis-water-triplet`: same water HF difference;
`tdscf.TDA`, `singlet=True` and `False`, `nstates=10`. Compare all
excitation energies in increasing order independently of block numbering.

| Root | Singlet difference | Triplet difference |
| ---: | ---: | ---: |
| 1 | −5.531686220194842e-13 | −5.341282971471628e-13 |
| 2 | −1.1324274851176597e-13 | −1.892930256985892e-14 |
| 3 | −3.0897506775318107e-13 | −1.5065726444163374e-13 |
| 4 | 2.020605904817785e-14 | 1.4721557306529576e-13 |
| 5 | −3.1463720517876936e-13 | −3.979039320256561e-13 |
| 6 | −4.796163466380676e-14 | 4.440892098500626e-14 |
| 7 | −4.4919623576333834e-13 | −4.2099657093785936e-13 |
| 8 | −5.0182080713057076e-14 | 1.1102230246251565e-15 |
| 9 | −8.881784197001252e-13 | −8.704148513061227e-13 |
| 10 | −7.673861546209082e-13 | −7.212008767965017e-13 |

The first tool run incorrectly required one BLAS thread even for the
converter, which links no BLAS and reports null. Correcting that context
check allowed the file comparison; adding O2 then exercised a correlated
ROHF case beyond the minimal N quartet. All common outputs were unchanged.
No limit changed. ROHF CIS/CISD were excluded because the class-sector
spaces of [CI-EQ-004](../formulation/ci/ci.md#ci-eq-004) are not determinant
truncations. This is a cross-check, not formulation evidence.

## Implementation acceptance

The acceptance of each part is in the [design](../design/ci.md#implementation-parts).
Each part records its measurements here, keeps the default test run within
the [run-time budget](README.md#test-run-time) and labels longer checks
`long`.

<a id="part-a-results"></a>
## Part A results (2026-12-19)

AI-assisted implementation (Pi, Claude Opus 5.5) from the MahoQC documents
only; no other quantum chemistry program's source, library or output was
used. Only measured results are recorded here.

**Scope of the symbolic script in part A.** [`verify_ci.py`](../../tools/symbolic/verify_ci.py)
implements every transformation of the [table above](#mathematical-checks)
except CI-TR-007 to CI-TR-010, which belong to the angular-momentum route of
part E. Registered as `symbolic-ci` (labels `M7;ci;symbolic`); the variant
`symbolic-ci-long` (label `long`) extends the exhaustive multiplet counts of
SPN-TR-002 to ten open shells. Results of the default run, all exact:

| Transformation | Checked |
| --- | --- |
| DET-TR-001 | 5630 string replacements of up to eight orbitals: operator product reordered by permutation parity equals the interval phase; beta replacements on every full determinant of up to four orbitals per spin take no sign from the alpha string |
| DET-TR-002, DET-TR-003 | Every matrix element on the Fock space of three orbitals (64 determinants) and on three sectors of four orbitals (76 determinants): spin-orbital Hamiltonian, [`DET-EQ-102`](../derivations/ci/ci.md#det-eq-102), both forms of [`DET-EQ-105`](../derivations/ci/ci.md#det-eq-105), [`DET-EQ-103`](../derivations/ci/ci.md#det-eq-103) with signs and [`DET-EQ-106`](../derivations/ci/ci.md#det-eq-106) agree per unique integral. Sub-check of [`DET-EQ-107`](../derivations/ci/ci.md#det-eq-107) in the sectors of four orbitals with label codes 0, 1, 3, 1: every determinant label equals the exclusive or of its occupied codes with doubly occupied orbitals cancelling, and every character of the group agrees with it; with the one-body integrals between different labels and the two-electron integrals of a nonsymmetric label product set to zero (the others independent), all 1284 elements between determinants of different labels that were nonzero vanish exactly, and 372 elements between different determinants of equal label remain nonzero |
| SPN-TR-001 | 1364 determinants of up to five orbitals, every projection: $\hat{\mathcal S}_x^2+\hat{\mathcal S}_y^2+\hat{\mathcal S}_z^2$ equals [`SPN-EQ-101`](../derivations/ci/ci.md#spn-eq-101) and $\hat{\mathcal S}_-\hat{\mathcal S}_++\hat{\mathcal S}_z(\hat{\mathcal S}_z+1)$ |
| SPN-TR-002 | Multiplet counts and dimensions of [`SPN-EQ-103`](../derivations/ci/ci.md#spn-eq-103) for zero to eight open shells and every projection (exhaustive, exact kernels); for up to six open shells the ordered projector is idempotent, symmetric, of rank $f(k,\mathcal S)$, and every stage multiplies the exact eigenvectors of each spin by $m$ of [`SPN-EQ-105`](../derivations/ci/ci.md#spn-eq-105); the contraction and growth statements hold for every spin set up to $2\mathcal S=8$ |
| SPN-TR-003 | [`SPN-EQ-106`](../derivations/ci/ci.md#spn-eq-106) on exact spin eigenvectors of zero projection of up to four orbitals, the flip phase $(-1)^{n^2}$, and the exact (algebraic) eigenvectors of a rational two-orbital Hamiltonian |
| CI-TR-001 | [`CI-EQ-101`](../derivations/ci/ci.md#ci-eq-101) for three partitions (four orbitals with inactive {0} and {0, 2}, five with {1}), with the inactive creators placed before the active determinant |
| CI-TR-002 | [`CI-EQ-102`](../derivations/ci/ci.md#ci-eq-102) under Cayley rotations of each class of five orbitals on the whole Fock space; [`CI-EQ-103`](../derivations/ci/ci.md#ci-eq-103) for 1603 class occupations |
| CI-TR-003 | [`CI-EQ-104`](../derivations/ci/ci.md#ci-eq-104): the energy derivative for every orbital pair of a reference with one closed, two open and two virtual orbitals; [`CI-EQ-105`](../derivations/ci/ci.md#ci-eq-105) for two closed and two virtual orbitals |
| CI-TR-004 | [`CI-EQ-106`](../derivations/ci/ci.md#ci-eq-106) blocks and energies; [`CI-EQ-107`](../derivations/ci/ci.md#ci-eq-107) characteristic polynomial of the CISD subspace reached from the reference (dimension $m+1$) for one to three copies; full CI of two copies equals the Kronecker sum |
| CI-TR-005 | [`CI-EQ-109`](../derivations/ci/ci.md#ci-eq-109) for one to six open orbitals and every projection (whole-sector kernels up to four, per configuration after an explicit check that $\hat{\mathcal S}^2$ keeps the configuration); [`CI-EQ-110`](../derivations/ci/ci.md#ci-eq-110) content and size for the 64 class sizes with entries up to three; RHF $L\le1$, $L\le2$ equal rank truncation |
| CI-TR-006 | [`CI-EQ-111`](../derivations/ci/ci.md#ci-eq-111) for four rational bases of a four-root cluster: grouped energies exact, the diagonal alone wrong but within half the split |
| DAV-TR-001 | [`DAV-EQ-101`](../derivations/ci/ci.md#dav-eq-101) polynomial identity for four weights; [`DAV-EQ-103`](../derivations/ci/ci.md#dav-eq-103) equals the average of [`DET-EQ-106`](../derivations/ci/ci.md#det-eq-106) for 24 configuration and projection choices |

Nine deliberate corruptions of a scratch copy of the script (dropped
contraction term, exchange sign of the normal-ordered line, inclusive
interval, missing $\hat N_{\beta}$, a missing CI-EQ-110 set, a wrong
averaging weight, a wrong inactive exchange factor, swapped Brillouin
spins, a wrong $A^{(1)}$ coefficient) were each rejected; a tenth, reversing
the upper stage order, was not, as expected, because the exact product does not
depend on the order (the ordering is numerical, and the stage statements are
checked separately). In the fix after review, four more corruptions were
each rejected: a kept two-electron integral with a nonsymmetric label
product and a wrong label code of one orbital in the determinant labels
(both by the [`DET-EQ-107`](../derivations/ci/ci.md#det-eq-107) sub-check), and
in SPN-TR-003 a wrong eigenvalue target and an eigenvector perturbed by
$10^{-6}$ in one component (both by the exact test of the unmodified
Rayleigh quotient, which a numerical value now only selects).

The long variant (`python3 tools/symbolic/verify_ci.py --long`, the final
script of the fix, `nice -n 19` on the shared host) passed in 239 s wall
time (2026-12-20); it differs from the default run only in the multiplet
counts of SPN-TR-002, for up to ten open shells.

**Independent verifier.** [`ci-oracle.py`](../../tools/reference/ci-oracle.py)
uses the Python standard library only (no NumPy, no SymPy) and no production
code. The registered test `ci-oracle-spaces` (labels `M7;ci;oracle`) runs
`test_ci_spaces --dump`, which writes the 25 spaces of
[`cases.hpp`](../../modules/ci/tests/cases.hpp) (every model; RHF and ROHF
with one to three open orbitals; spins below, at and above
$\mathcal S_{\mathrm{ref}}$; positive, zero and negative projections; a C2v-like
and a D2h-like catalogue in nonmonotonic order; symmetry off; zero and one
electron), and checks them as described [above](#independent-oracles). No
fixture is committed; the dump is regenerated at every run
(`python3 tools/reference/ci-oracle.py --check-dump <build>/modules/ci/test_ci_spaces`).
Result: 25 cases, 512 determinants and 347 strings with replacement tables
agree; every $4\hat{\mathcal S}^2$ matrix is identical; spin-state counts
equal exact kernel dimensions. Every binary64 projector element lies
within its forward bound $8K(w+2)e\prod_kg_k$ of the exact rational
projector (with $K$ stages, $w$ the largest number of nonzeros in a row of
$\hat{\mathcal S}^2$ and
$g_k=(\lVert\hat{\mathcal S}^2\rVert_\infty+\mathcal S'(\mathcal S'+1))/|\mathcal S(\mathcal S+1)-\mathcal S'(\mathcal S'+1)|$).
The verifier prints the two extremes; with the dump of the GCC Debug
all-types build with sanitizers of the fix it printed: largest deviation
$3.66\times10^{-16}$, 0.103 % of its bound (`fci-quartet-negative-c2v`,
$2\mathcal S=3$); largest ratio to the bound 0.167 %, deviation
$3.7\times10^{-17}$ (`fci-doublet-c2v`, $2\mathcal S=1$).
Nine tampered dumps (a rank, two swapped ranks, a pair sign, the order of two
singles, a symmetric $\hat{\mathcal S}^2$ element, a projector element changed by
$10^{-9}$, a spin count, the target label, a dropped block) were each
rejected; in the fix, a projector element of `fci-quartet-negative-c2v`
($2\mathcal S=3$) changed by $10^{-9}$ and by $10^{-12}$ was again rejected.

**Typed checks.** `ci-spaces` ([`test_spaces.cpp`](../../modules/ci/tests/test_spaces.cpp),
labels `M7;ci`) runs the integer checks and the typed checks in binary32,
binary64 and, when enabled, binary128; `ci-spaces-mpfr` (same labels,
registered only with MPFR) runs `test_ci_spaces mpfr`, the MPFR typed pass
alone, with every case. Without MPFR the argument `mpfr` is refused (exit
status 1), as is any other argument except `--dump`. The checks are, for
every case: strings, ranks (a permutation of
$0,\ldots,\binom{n}{N}-1$), group and block order, lookup, and every single
and pair replacement against signed operator products on full determinants;
in every enabled scalar type, that $\hat{\mathcal S}^2$ is exactly symmetric with
quarter-integer elements, that its eigenvalue multiplicities from
`symmetric_eigen` equal [`SPN-EQ-002`](../formulation/ci/ci.md#spn-eq-002) and add
up to the dimension, and that each projector is symmetric, idempotent, of
trace $d_{\mathcal S}$ and maps into spin $\mathcal S$ within the forward bound above
with the type's $e$; a contaminated vector projects to an accepted spin and
the acceptance is selective. Integer checks: the
[`CI-EQ-110`](../derivations/ci/ci.md#ci-eq-110) size for all 64 class sizes with
entries up to three; for RHF the CIS and CISD dimensions, $n_{\mathrm C}n_{\mathrm V}$
singlet and triplet CIS states and $L\le1$ for $\mathcal S\ne0$; refusals
(`invalid_input` at `ci.twice_ms`, `unsupported` beyond the 64-bit index with
$\binom{66}{33}$ representable and $\binom{68}{34}$ not, `internal_error` for
malformed data). Added in the fix after review: the projector stage list
(the private helper [`spin_stages.hpp`](../../modules/ci/src/spin_stages.hpp)
that `project_spin` iterates) against twelve literal lists written from
[`SPN-EQ-105`](../derivations/ci/ci.md#spn-eq-105) for
$(2|\mathcal M_S|,k_{\max},2\mathcal S)$ with $\mathcal M_S=\mathcal S$ and
$\mathcal M_S<\mathcal S$, $\mathcal S$ at the minimum and at the maximum, even and
odd electron counts, a single spin, and $2\mathcal S$ above the largest
open-shell count; literal `admitted_levels` of
[`CI-EQ-004`](../formulation/ci/ci.md#ci-eq-004) for ROHF CIS and CISD with
$\mathcal S<\mathcal S_{\mathrm{ref}}$, $=\mathcal S_{\mathrm{ref}}$ and
$>\mathcal S_{\mathrm{ref}}$ and for RHF; and in `rohf2-cis-singlet`
($k=2$, $2\mathcal M_S=2\mathcal S=0$) that the sector $L=0$ is one block of
the four determinants with each open orbital doubly occupied in turn and the
two open-shell determinants, that $\hat{\mathcal S}^2$ maps it into itself with
$(\hat{\mathcal S}^2)^2=2\hat{\mathcal S}^2$ and trace 2 there (exact in binary64:
three singlets and one triplet component), and that `count_states` of the
same two-orbital sector gives $d_0=3$ and $d_1=1$
([`CI-EQ-109`](../derivations/ci/ci.md#ci-eq-109)).

**Mutation evidence.** Scratch copies of `modules/ci`, each compiled with the
new test against the unmodified `core` and `linalg` (GCC with AddressSanitizer
and UndefinedBehaviorSanitizer); production files were not edited. The
unmutated control passed both the typed test and the verifier. Every
mutation failed both:

| Mutation | Typed test | Verifier |
| --- | --- | --- |
| Wrong single-replacement sign for one interval length | Replacement sign | Single replacement of `fci-doublet-c2v` |
| Off-by-one rank formula | Enumeration self-check | Enumeration self-check in the dump |
| Off-by-one stored rank | Missing replaced string | Missing replaced string in the dump |
| Missing part of a sector (one spin distribution of $h_{\mathrm c}=n_{\mathrm v}=1$) | CI-EQ-110 size | Space not spin complete |
| Missing sector ($h_{\mathrm c}=n_{\mathrm v}=1$) | CI-EQ-110 size | Determinant set of `rhf-cis-singlet` |
| Wrong doubly occupied term in $\hat{\mathcal S}^2$ | Multiplicities | $4\hat{\mathcal S}^2$ matrix |
| Projector stage dropped (lowest spin) | Range not of spin $\mathcal S$ | Projector element |
| RHF rule applied to ROHF ($\mathcal S_{\mathrm{ref}}=0$) | CI-EQ-110 size | Determinant set of `rohf1-cis-doublet` |
| CIS rule inverted | CI-EQ-110 size | Admitted levels of `rhf-cis-singlet` |

In the fix after review, mutations of a scratch copy of the working tree
were rebuilt in one GCC Release all-types tree and run through
`ci-spaces`, `ci-spaces-mpfr` and `ci-oracle-spaces`; the unmutated control
passed all three:

| Mutation | `ci-spaces` | `ci-spaces-mpfr` | Verifier |
| --- | --- | --- | --- |
| Upper projector factors in increasing $\mathcal S'$ (in the stage helper) | Fails: SPN-EQ-105 stage order | Passes | Passes (the exact product does not depend on the order) |
| CIS rule `<=` instead of `==` ($\mathcal S<\mathcal S_{\mathrm{ref}}$ admits only $L=1$) | Fails: CIS levels for $\mathcal S<\mathcal S_{\mathrm{ref}}$ | Passes (no level check in the typed pass) | Fails: determinant set of `rohf2-cis-singlet` |
| One projector stage dropped (in `project_spin`) | Fails: range not of spin $\mathcal S$ | Fails: range not of spin $\mathcal S$ | Fails: projector element |

An unknown argument and `mpfr` together with another argument were refused
(exit status 1, usage message); `mpfr` in a build without MPFR was refused
(exit status 1), and there `ci-spaces-mpfr` is not registered.

**Run time and configurations.** See [part A measurements](#part-a-measurements).

<a id="part-a-measurements"></a>
### Part A measurements

Each configuration was configured, built (`-j4`) and tested with
`ctest -j2` under `nice -n 19` with `OPENBLAS_NUM_THREADS=1`, one at a time on
a shared host under load from other users. Seconds are wall-clock times of
the test.

| Configuration | Suite | `ci-spaces` | `ci-oracle-spaces` | `symbolic-ci` |
| --- | --- | ---: | ---: | ---: |
| GCC Debug, AddressSanitizer and UndefinedBehaviorSanitizer, binary32 and binary64 | 339/339 passed, 1311 s | 7.34 (7.17 after the fix below) | 4.64 (4.98) | 9.26 |
| Clang Release, binary32 and binary64 | 339/339 passed, 196 s | 0.04 (0.04) | 3.84 (3.69) | 8.56 |
| GCC Debug with sanitizers, all four types | 504/506 in the first run (below); after the fix the four affected tests passed | 27.20 | 5.08 | 8.17 |
| GCC Release, all four types | 506/506 passed, 395 s | 1.31 | 4.09 | 8.90 |

The first build with MPFR failed because `math::abs` of an MPFR expression
template did not deduce its type; the calls now name it (`math::abs<Real>`)
and the affected tests were rerun and passed. `ci-spaces` then took about
27 s in the all-types Debug build with sanitizers, close to the per-test
budget, mostly in the MPFR pass; the fix after review moved that pass into
`ci-spaces-mpfr` ([fix measurements](#part-a-fix-measurements)).

Existing programs are unchanged: every regression and sample input (68
regression cases, 60 successes and 8 expected errors, and 24 samples) was run
with an all-types Release build of the commit this work starts from
(`c03d35b`) and with this build;
standard output (apart from the build and work paths, `source_revision`,
`started` and `wall_time`), standard error, exit status and the SHA-256 of
all 193 side-car files were identical.

<a id="part-a-fix-measurements"></a>
### Part A fix measurements (2026-12-20)

The four configurations of the part A table were rebuilt (`-j4`) and
tested once each with `ctest -j2` under `nice -n 19` with
`OPENBLAS_NUM_THREADS=1`, one after the other on the shared host under load
from other users. Seconds are wall-clock times of the test.

| Configuration | Suite | `ci-spaces` | `ci-spaces-mpfr` | `ci-oracle-spaces` | `symbolic-ci` |
| --- | --- | ---: | ---: | ---: | ---: |
| GCC Debug, AddressSanitizer and UndefinedBehaviorSanitizer, binary32 and binary64 | 338/339 passed, 1300 s (`scalar-rules` failed, below) | 7.33 | not registered | 5.08 | 9.35 |
| Clang Release, binary32 and binary64 | 338/339 passed, 196 s (`scalar-rules` failed, below) | 0.04 | not registered | 4.24 | 9.22 |
| GCC Debug with sanitizers, all four types | 507/507 passed, 3056 s | 11.78 | 16.51 | 5.31 | 9.06 |
| GCC Release, all four types | 507/507 passed, 392 s | 0.42 | 0.92 | 4.30 | 9.05 |

In the first two runs `scalar-rules` found two `auto` declarations and two
scalars declared as `Binary64` in the new $L=0$ check of the typed test; the
check was rewritten as a function template over the scalar type, called
with binary64, before the last two configurations were built. The first two
configurations were then rebuilt and only `scalar-rules`, `compile-flags`,
`ci-spaces` and `ci-oracle-spaces` were rerun: all passed (`ci-spaces` 6.72 s
and 0.04 s). The all-types Debug build had started compiling while the test
was rewritten; to exclude an earlier version of it, that configuration was
rebuilt afterwards and the same tests plus `ci-spaces-mpfr` were rerun: all
passed (`ci-spaces` 10.86 s, `ci-spaces-mpfr` 17.05 s). The split keeps both tests well below the per-test budget in
the slowest configuration (11.78 s and 16.51 s against the 27.20 s of the
single test in part A). The mutation runs above were repeated with the
rewritten test, with the same outcomes.

Existing programs are unchanged: the comparison of part A was repeated with
the all-types Release build of this fix against the same build of `c03d35b`
(68 regression cases, 60 successes and 8 expected errors, and 24 samples;
standard output with the same fields normalized, standard error, exit status
and the SHA-256 of all 193 side-car files identical).

<a id="part-b-results"></a>
## Part B results (2026-12-20)

AI assistance: Pi, GPT 6.3 astra. The source basis is the existing
[M7 record](#source-fidelity), not a new reading or external comparison.
Part A already covers DET-TR-002, DET-TR-003, CI-TR-001 and DAV-TR-001;
no symbolic transformation was assigned to B.

**Implementation check.** The [independent verifier](../../tools/reference/ci-oracle.py)
regenerates the [typed test](../../modules/ci/tests/test_hamiltonian.cpp)
inputs in memory. Run `ctest --test-dir <build> -R '^ci-oracle-hamiltonian$' -V`.
It checks the determinant sets from the part A dump, then uses signed
creation and annihilation on full spin-orbital bit patterns. It sums both
orders of the two electrons with a half and the bare Coulomb integral.
It neither subtracts exchange explicitly nor folds the inactive orbitals.
The filled-core vacuum gives the constant and the one-active-electron
sector minus that constant gives the one-body matrix. The inactive columns
come first, so moving their beta creators through a fixed number of active
alpha creators changes every determinant by the same sign. Means are taken
directly over all diagonal entries with the same spatial occupations.

Inputs are synthetic, not SCF solutions: identity metric, nuclear constant
11/32 hartree, symmetric one-body and eightfold two-body AO data from
`Random(7100 + case_index)` (zero-based [case order](../../modules/ci/tests/cases.hpp)),
with forbidden products zero under the generator labels. Nonfrozen cases
use the catalogue labels; all three frozen cases use zero labels, even
`fci-empty` with active catalogue `[0,1]`. Its active vacuum action sees
only the constant. The verifier uses direct AO sums and exact
`Fraction` arithmetic. The AO two-body numerators include a factor 15 to
cancel odd denominators in the spin averages through six open shells.
All values exchanged with the test are checked to be exact multiples of
1/1024 with scaled magnitudes below $2^{24}$. Comparisons require equality,
including in binary32; no tolerance was fitted.

The all-types scratch check passed for 25 Hamiltonians, 22,136 matrix
entries per type, in binary32, binary64, binary128 and MPFR-256. This
includes every unit column, an alternating-sign vector and both diagonals.
`fci-singlet-off` has one inactive orbital and compensated SCF contractions;
`rohf2-cis-singlet` and `fci-empty` have two inactive orbitals and ordinary
contractions. These use a permuted four-column Hadamard rotation, including
mixing between the inactive and active columns. The remaining cases have
no inactive orbitals. Every canonical transformed value, dense permutation
and pair slice agreed with the direct sums. At 16 orbitals and 1 MiB the
batched transform passed the peak and batch-origin checks in the three
IEEE types and refused the insufficient budget in MPFR-256.

**Mutation evidence.** Each scratch variant replaced one production
translation unit linked to the all-types Release test. The unchanged
control passed; all seven variants exited 1 at these checks:

| Mutation | First rejection |
| --- | --- |
| Reverse mixed-spin two-electron sign | `fci-doublet-c2v`, Hamiltonian column |
| Drop same-spin exchange | `fci-doublet-c2v`, Hamiltonian column |
| Add back the inactive exchange matrix to cancel its subtraction | `fci-singlet-off`, filled-core one-electron Fock element |
| Count the core two-electron energy twice | `fci-singlet-off`, filled-core vacuum energy |
| Exchange middle indices in the dense permutation map | `fci-doublet-c2v`, dense permutation |
| Return the exact diagonal in place of the average | `fci-doublet-c2v`, spin-averaged diagonal |
| Exchange middle indices when reading the transformed rectangle | `fci-doublet-c2v`, dense permutation |

**Suites.** Single sequential configure, build (`-j4`) and CTest (`-j2`)
per configuration, `nice -n 19`, `OPENBLAS_NUM_THREADS=1` on the shared
host. All configurations and builds succeeded. Times are wall seconds.

| Configuration | Suite | `ci-oracle-hamiltonian` |
| --- | --- | ---: |
| GCC Debug with sanitizers, binary32 and binary64 | 340/340 passed, 3068.28 s | 8.94 |
| Clang Release, binary32 and binary64 | 340/340 passed, 267.63 s | 2.72 |
| GCC Debug with sanitizers, all types | Interrupted after 66/508, 63 passed, 3 timeouts | 141.05 (direct) |
| GCC Release, all types | 508/508 passed, 6156.55 s | 15.00 |

In all-types Debug, the MPFR-256 regressions `sym-rhf-ethylene`,
`sym-detect-icosahedron` and `scf-rhf-water-631g` reached their wall limits
(301.08, 301.07 and 300.72 s). CTest later terminated by signal 15
(status 143, 16,073 s elapsed): Claude stopped it under host load by
owner choice on 2026-12-20, not because of a part B defect. Neither the suite
nor the timed-out cases were repeated. The new test had not started; its
first run, directly with the same verifier and Debug binaries, passed
(21.14 s user, 5.21 s system). This is not a complete all-types Debug pass.

**Compatibility with `db24276`.** The [M6 kernel](../../modules/posthf/src/transform.cpp)
and [tests](../../modules/posthf/tests/test_transform.cpp) are unchanged.
The three completed suites passed every M6 test (23, 23 and 27 respectively),
including all ten MP2 regressions each. In separate all-types Release
builds of the archived commit and the working tree, scratch copies of the
M6 rectangular test emitted the values visited at all four depths, including
inexact dots and clipped batches. All 10,552 values per precision matched
bit for bit: object bytes for binary32, binary64 and binary128; exact base-two
significand and exponent, sign including zero and precision for MPFR at 256,
257 and 512 bits. This comparison checks the transformation itself, not
only the final energies.

Across the same builds all 68 regression inputs (60 successes, 8 expected
errors) and 24 samples gave identical exit status, standard error, standard
output apart from build/work paths, `source_revision`, `started` and
`wall_time`, and SHA-256 digests for all 193 side-cars.

### Part B review criteria

Keep the independent 25-case comparison. For each enabled real type:

- B03: in the same reversed 16-column, 1 MiB test require the exact count,
  peak and every retained value in [`CI-EQ-108`](../derivations/ci/ci.md#ci-eq-108)
  order, including later batches and the clipped tail. Encode each AO orbit
  independently with sorted base-16 digits. Retain width-one refusal.
- B04: require `internal_error` at both bounds of each dense access index
  and for each wrong slice extent. Check an offset padded slice and every
  surrounding sentinel exactly.
- B05: require exact symmetry after an inexact projection and exact agreement
  of core and projected element with public M3 RHF builds for both compensation
  settings. Require distinct reference elements under cancellation. These
  are wiring checks, not independent energy references.

Require a passing scratch control and assertion failures for losing later
unequal pairs, second-pair validation, slice stride or shape checks, the
mirror or the compensation flag. Raw products need not differ on every BLAS.

<a id="part-b-review-results"></a>
### Part B review results (2026-12-20)

AI assistance: Pi, GPT 6.3 astra. Tests and evidence only, from the same
MahoQC sources. The [typed test](../../modules/ci/tests/test_hamiltonian.cpp)
passed the criteria above. The single nonempty budget transform checked
9,316 representatives at widths 15, 7 and 3 (binary32, binary64 and
binary128); MPFR-256 refused width one. The projection used two exact
Hadamard columns and a symmetric half-spacing perturbation. With four
inactive coordinate columns the active Coulomb sum has two half spacings
between opposite units. The two M3 references differed in the selected
active element in every type; both settings matched, including core energy.

**Scratch mutations.** A freshly compiled GCC all-types Release tester
passed unchanged (exit 0). Each variant exited 1 in binary32, the first
type, with the following first diagnostic:

| Change | Diagnostic |
| --- | --- |
| 9: zero unequal first pairs after the first batch | `batched canonical integral` |
| 8: omit the second pair check in `value` | `value r bound` |
| 6: omit projection mirror | `projected Fock mirror` |
| 7: force ordinary summation; separately force compensation | `RHF compensation flag` |
| Ignore destination stride; separately overwrite the preceding sentinel | `slice padding` |
| Skip row or column validation separately | `slice row count`, `slice column count` respectively |
| Skip slice index validation | `slice p bound` |

Reversing singles (selector 2) is equivalent for the real symmetric one-body
matrix and within-pair ERI symmetry. This does not test complex orientation.

**Fix suites.** Same sequential settings as above, one successful configure,
build and CTest invocation each. Observed wall seconds only.

| Configuration | Selection and result | `ci-oracle-hamiltonian` |
| --- | --- | ---: |
| GCC Debug with sanitizers, two types | Whole suite 340/340, 7021.37 s | 18.22 |
| Clang Release, two types | Whole suite 340/340, 1021.11 s | 9.66 |
| GCC Debug with sanitizers, all types | Focused 35/35, 75.82 s | 17.24 |
| GCC Release, all types | Whole suite 508/508, 378.84 s | 2.41 |

The focus covered the four CI tests, posthf/MP2 (including four samples,
ten regressions and symbolic transformation), symbolic CI, both scalar-rule
tests and compile flags. This was not a whole all-types Debug run. R10
preallocation for simultaneously live payloads and tables remains with
[part F](../design/ci.md#clarified-in-implementation-m7-part-b).

**Fix compatibility.** Against the verified `db24276` archive in equivalent
all-types Release builds, all 68 regressions (including eight expected
errors) and 24 samples had identical inputs and referenced geometries,
exit codes, stderr, stdout with only the original exclusions above, and
names and SHA-256 digests of 193 side-cars. The M6 kernel and tests remain
unchanged; the bounded bitwise probe above was not repeated. No external
validation or milestone closure is claimed.

<a id="part-c-results"></a>
## Part C results (2026-12-20)

AI assistance: Pi, GPT 6.3 astra. The [source record](#source-fidelity)
and part A symbolic checks DAV-TR-001 and CI-TR-006 are unchanged. This
part checks the [implementation](../design/ci.md#eigensolvers), not a new
formulation or an external program. Initial scientific measurements used GCC Release,
serial OpenBLAS and the four enabled real types, MPFR at 256 bits.

### Spectra and thresholds

`ctest --test-dir <build> -V -R '^ci-(oracle-)?solver$'` runs the
[typed checks](../../modules/ci/tests/test_solver.cpp) and the independent
[verifier](../../tools/reference/ci-oracle.py) (`--solver` followed by the
test binary). No fixture is stored. The latter used four unlabelled
orbitals, two electrons, the B generator with `Random(7200)` and no
rotation, core energy −5/4 hartree. The rational spin kernels came from
Cartesian spin actions. The verifier checked invariance under the full
spin-orbital matrix, formed the characteristic polynomial in each kernel
by Newton identities and found as many disjoint sign-changing brackets
as the degree. A grid of spacing 1/64 followed by 300 exact bisections
per root gave 10 singlets and 6 triplets, and 3 of each for the singles
configurations. Dyadic inputs and bracket midpoints went to the tester
as exact decimals. These synthetic integrals test sector spectra, not
stationarity of an RHF reference.

Both solvers passed for all these roots in CIS, CISD, full CI and all-active
CASCI as applicable, including full-CI triplets at all three projections.
Davidson also passed for one and two requested full-CI roots at zero
projection. The initial test checked the full-CI zero-projection flip, signs, orthonormality,
spin and residuals recomputed with the unshifted Hamiltonian. At the scales
of [Precision and tolerances](#precision-and-tolerances), a scratch pilot
without the energy assertion gave worst normalized errors 1.1532 and
1.3024 (binary64, dense and Davidson), 1.8114 and 1.7675 (binary128),
rounded up. We used $c=32$ for the acceptance runs: the next integer
above the pilot maximum was 2, multiplied by an extra chosen safety margin
of 16 informed by the largest dot length. The pilot already includes
accumulation; this is neither a measured backend spread nor a proof.
The gap term used consecutive same-spin brackets (previous gap for the
last root). No widening after testing.

| Type | $\tau_r$ | $\tau_E$ | $\tau_{\mathcal S^2}$ | Max error / rounding scale, dense / Davidson | Max residual (hartree) | Max absolute spin-squared error | Max iterations |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| binary32 | 5.13242e-5 | 4.62560e-5 | 2.76214e-3 | 2.113 / 2.218 | 4.194e-6 | 4.768e-7 | 6 |
| binary64 | 1.45519e-11 | 4.80034e-12 | 1.19209e-7 | 1.153 / 1.302 | 5.983e-15 | 8.882e-16 | 7 |
| binary128 | 4.13590e-25 | 1.70542e-26 | 1.11022e-16 | 1.811 / 1.767 | 4.380e-33 | 9.630e-34 | 7 |
| MPFR | 2.14340e-57 | 6.22302e-61 | 3.32480e-38 | 1.509 / 2.535 | 5.890e-76 | 6.909e-77 | 7 |

### Cluster and iteration controls

The [cluster routine](../../modules/ci/src/cluster.hpp) ran on 48 bases
per type (three plane rotations per basis, `minstd_rand(7201)`) in a
12-dimensional commuting pair. The first three energies are centred at
−76 hartree with spins 0, 1, 0. The adjacent gap is 1e-6 hartree for
binary64 and one eighth of the computed cluster width otherwise. The
negative control measures the lower singlet energy from just the two
Rayleigh quotients after spin rotation. The actual CI adapter also
separated an exactly degenerate singlet and triplet in two orbitals.

In the shift check one electron occupies eight orbitals with diagonal
0 through 7/2 in half steps and adjacent coupling 1/8 hartree. The CI
shift is −76 hartree, the entire constant. The control applies the
unshifted action with the same five initial coordinates. The binary32
residual was similar on these inputs; no general speedup or reduction
of the residual floor follows from this comparison. All entries below
except iterations are absolute values in hartree.

| Type | Max grouped energy error | Max diagonal-only error | Shifted residual | Unshifted residual | Energy difference | Restart stress iterations |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| binary32 | 5.341e-5 | 2.486e-2 | 1.82522e-5 | 1.82538e-5 | 0 | 47 |
| binary64 | 8.527e-14 | 9.337e-7 | 1.279e-17 | 1.589e-14 | 1.421e-14 | 89 |
| binary128 | 6.163e-32 | 1.052e-15 | 2.274e-35 | 2.412e-35 | 1.233e-32 | 161 |
| MPFR | 6.633e-75 | 3.034e-37 | 8.221e-79 | 2.785e-76 | 0 | 362 |

A separate scratch run of `shift_check` requested four roots and thus
all eight starts on both paths. With no truncation error in the initial
span, binary32 gave first-root residuals 3.84526e-9 shifted and 8.53327e-6
unshifted, energies differing by 7.62939e-6 hartree. In the other three
types the first-root measurements matched the table above.

The stress problem is the 26-site path Laplacian, one endpoint start,
zero diagonal model, capacity 24. The initial binary128 test exhausted
100 iterations. This deliberately unpreconditioned case now specifies
$100+4p$ iterations to exercise repeated restarts at increasing precision;
the thresholds and production default 100 did not change. The ordinary
cases fit the default but it is not sufficient for every operator. Other
checks covered a projected-out start, dependent starts, ranked ties,
the sign and guard at zero gap, an already converged direction, fresh
images, loss of symmetry, excess roots, an unresolved input tolerance,
iteration exhaustion and exact stagnation.

### Dense limit calibration

A separate scratch timing (not a default test) exercised `solve_block`
with one requested singlet at zero projection, two electrons, all labels
zero, full CI, zero repulsion, core −1, diagonal $i(i+1)/32$ for zero-based
orbital $i$ and adjacent coupling 1/64. `auto` selected dense for 32 or 16
orbitals at the respective limits, Davidson with one more orbital. At the
limit we also forced Davidson. Times are process CPU seconds on this host,
not a crossover model. Calls include residual and cluster work.

| Type | Limit | Dense seconds / calls | Davidson seconds / calls | Dense / Davidson residual (hartree) | Above limit: dimension / Davidson seconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| binary32 | 1024 | 41.790 / 3072 | 0.094 / 7 | 7.108e-7 / 2.659e-5 | 1089 / 0.093 |
| binary64 | 1024 | 50.913 / 3042 | 0.187 / 12 | 1.775e-16 / 3.269e-12 | 1089 / 0.177 |
| binary128 | 256 | 4.496 / 753 | 0.089 / 20 | 1.083e-34 / 7.663e-26 | 289 / 0.104 |
| MPFR | 256 | 11.365 / 753 | 0.489 / 43 | 8.674e-78 / 1.272e-58 | 289 / 0.562 |

Davidson was faster for this one well-separated low root. The reviewed
limits are retained as bounds for automatic **complete** diagonalization,
not claims of optimal performance. The default memory budget was not
exercised: precharging the run belongs to part F.

### Initial mutations, suites and compatibility

A scratch GCC all-types Release control passed. Each variant rebuilt the
changed translation unit outside the working tree and exited 1. The last
variant rebuilt both the adapter and tester with the changed private header.

| Mutation | First rejection |
| --- | --- |
| First absolute component instead of Euclidean norm | Euclidean residual |
| Omit the first basis direction from both orthogonalization passes at width two and above | Converged direction retained |
| Reverse correction sign | Preconditioner sign before projection |
| Set the CI shift to zero | Ranked projected starts |
| Do not project start vectors | Projection and application counts; also stagnation in the independent verifier run |
| Disable dense clustering with a negative width | Unresolved spin squared 1 |
| Suppress stagnation detection | Iteration exhaustion instead of stagnation |
| Reverse the dense root order | Ordered degenerate roots |
| Reverse start tie order | Ranked start tie and width |
| Negative guard at zero | Shifted guard |
| Keep the diagonal only after spin rotation | Grouped versus diagonal-only energies |

One sequential configure and build (`-j4`) per tree succeeded. CTest ran
once per selection (`-j2`), all under `nice -n 19`, `OPENBLAS_NUM_THREADS=1`.
Times are wall seconds. The only failure was an absent explicit anchor
for the precision section here. After adding it the link check and the
focused `repository-policy` rerun in GCC Debug passed (5.00 s for the
latter). No timeout or whole-suite retry occurred.

| Configuration | Selection and first result | `ci-solver` | `ci-oracle-solver` |
| --- | --- | ---: | ---: |
| GCC Debug with sanitizers, two types | All, 341/342, 1438.27 s | 0.19 | 1.01 |
| Clang Release, two types | All, 342/342, 216.09 s | 0.01 | 0.90 |
| GCC Debug with sanitizers, all types | Excluding `^regression:`, 302/302, 2408.63 s | 28.34 | 4.31 |
| GCC Release, all types | All, 510/510, 586.14 s | 2.41 | 0.77 |

All-types Release against a separate build of `git archive 6daab4a`:
68 regression inputs (60 successes and 8 expected errors) and 24 samples
matched in exit status, stderr, stdout excluding build and work paths,
`source_revision`, `started` and `wall_time`, and names and SHA-256 hashes
of all 193 side-cars. No executable or manual contract changed.

<a id="part-c-review"></a>
### Part C review criteria (2026-12-21)

Check dense rejection against a permissive one-root measurement, including
an explicit working spacing, default and equality controls. Probe both sides
of the automatic limits and the cluster width, two-pass orthogonality,
restart width, a signed sub-guard gap, energy change and fresh rejection.
Extend the flip check to CISD blocks and compare common roots directly
with one Davidson allowance, retaining the independent bracket tests.

<a id="part-c-fix"></a>
### Part C fix results (2026-12-21)

AI assistance: Pi, GPT 6.3 astra. The original dense path measured but
never enforced the final limit. On the eight-site hopping problem, the
GCC all-types Release preflight measured these fresh one-root norms with
a permissive 1 hartree limit. Automatic and forced dense agreed. Both
refused the indicated tighter requests with `numerical_failure` identifying
the dense residual, measured norm and limit. Repeating with the measured
norm as limit passed, as did the default at −76. Half a working spacing
was rejected as `invalid_input` before either dense solve. The tests require a
factor of two failure margin, not these particular rounded values.

| Type | Core (hartree) | Limit (hartree) | Norm (hartree) |
| --- | ---: | ---: | ---: |
| binary32 | −76 | spacing 1.19209e-7 | 8.53327e-6 |
| binary64 | −76 | spacing 2.22045e-16 | 1.58944e-14 |
| binary32 | −1000 | default 5.13242e-5 | 2.83238e-4 |

On all four types the tests checked the following:

- A start differing from $(1,1,0)$ by $4\sqrt e$ in the third coordinate
  survived; the sum of its first two components after orthogonalization
  and normalization was within $8e$ of zero at application. On the path,
  applications 25 and 26 both saw 26 projections: two retained vectors
  projected before rebuilding either image.
- A negative gap of half the guard at shifted Ritz value 2 gave a positive
  correction of magnitude $1/(2\sqrt e)$ before projection. For a change
  from 2 to 1, two iterations sufficed with change limit 2 but not 1/2.
  Fault injection (not a physical operator) added a unit transverse error
  only to the fresh action on an exact unit root: Davidson refused it.
- The returned spin tolerance was $8\sqrt e$. For a diagonal eight-site
  spectrum below one hartree, a first gap half or twice the predicted
  $8\sqrt e$ hartree width gave 19 or 17 applications: eight for assembly,
  eight for cluster scaling, two or zero for resolution and one final check.
  The [private dispatch decision](../../modules/ci/src/dispatch.hpp) chose
  dense at 1024 or 256 as applicable and Davidson one above. This boundary
  test did not repeat the large diagonalizations or timings.
- For every zero-projection singlet and triplet returned in full CI and
  CISD, both paths passed [`SPN-EQ-106`](../derivations/ci/ci.md#spn-eq-106)
  using exchanged group blocks and transposed local coordinates. The
  bracket checks still passed. At fixed model, spin, projection and label,
  each Davidson energy agreed directly with dense; the one-, two- and
  full-root Davidson runs agreed pairwise on their common roots where
  available. Each difference used just $\tau_r^2/\delta+32e\|H\|_1$,
  with the same consecutive bracket gap as above.

Scratch Clang binary32/64 controls passed both modes. Each mutation below
exited 1; the oracle mutations affect only the tester, not the reference.
The cluster count check precedes the large-offset refusal tests so that a
width error is distinguishable from a change in the measured residual.

| Mode | Mutation | Rejection |
| --- | --- | --- |
| Typed | One classical pass | Two-pass orthogonality |
| Typed | Retain only the requested root | First thick restart width |
| Typed | Require exact stationarity | Iteration limit on the permissive two-step solve |
| Typed | Omit fresh Davidson rejection | Missing fresh residual refusal |
| Typed | Guard only exact zero | Negative sub-guard gap |
| Typed | Spin tolerance $80\sqrt e$ | Spin tolerance |
| Typed | Resolve with one hundredth of the width | Dense cluster boundary applications |
| Typed | Always dense for automatic | Automatic solver boundary |
| Typed | Remove dense gate or substitute default limit (separate runs) | Missing dense residual refusal at explicit spacing |
| Typed | Reject equality | Dense residual refusal at the measured limit |
| Oracle | CISD identity instead of transpose or omit triplet minus (separate runs) | Zero-projection flip |
| Oracle | Perturb saved dense, full Davidson or single Davidson energy separately | Dense versus Davidson, partial versus full, single versus two-root respectively |

### Fix suites and compatibility (2026-12-21)

Each configuration and build succeeded, followed by one CTest run with
`-j2` and the same selections as in the initial runs. No failures or
timeouts. Times are elapsed seconds on a shared host, not benchmarks.

| Configuration | Selection and result | `ci-solver` | `ci-oracle-solver` |
| --- | --- | ---: | ---: |
| GCC Debug with sanitizers, two types | All, 342/342, 1094.45 s | 0.53 | 0.91 |
| Clang Release, two types | All, 342/342, 184.76 s | 0.01 | 0.74 |
| GCC Debug with sanitizers, all types | Excluding `^regression:`, 302/302, 3911.47 s | 24.88 | 5.22 |
| GCC Release, all types | All, 510/510, 1637.84 s | 11.82 | 1.57 |

The all-types Release comparison used a fresh build of `git archive 6daab4a`.
The scratch harness initially missed digits in executable names and omitted
`mkdir -p integrals` for two water samples. Both builds failed those samples
with different temporary filenames in the errors. After correcting the
harness and running the affected cases, all 68 regression inputs (including
eight expected errors) and 24 samples matched: inputs and geometry, exits,
stderr, stdout with only the initial run's exclusions, and names and SHA-256
hashes of 193 side-cars. No references changed.

<a id="part-d-results"></a>
## Part D results (2026-12-21)

The [typed test](../../modules/ci/tests/test_orbitals.cpp) used fresh
M3 solves, the [partition](../design/ci.md#ci-part-d), the part B
transformation and inactive Fock, and part C dense solves. No new source
reading or symbolic result. The following are implementation checks.

- Exact diagonal RHF: a zero occupied–virtual gap passed without an
  interior cut there. Both CASCI cuts selected the expected unit vectors
  even after permuting the input columns within classes. Gaps equal to
  the resolution failed at each cut, including the frozen FCI cut. Changing
  one energy by a quarter hartree gave a gate of one hartree. Metric damage,
  a negative change at the default limit with a looser request, a residual
  at the tighter requested limit and UHF (also under an RHF option) failed.
- Equilateral H3+ (side two bohr, one exponent-one s primitive per site):
  M2 integrals, RHF, D3h to C2v. The adapted columns obeyed the two parent
  site permutations, including opposite characters for the degenerate
  virtual pair. Cutting that pair failed. H2 at two bohr with the same
  basis gave codes `0,1` in D2h both from D∞h and from a requested D2h,
  with catalogue `7,3,5,1,6,2,4,0` including absent labels.
- Linear two-site **model** (Li and H sites, not molecular integrals):
  identity metric, diagonal one-body entries `-4,-1,-1,3,1` for s, three
  Cartesian p functions and s, and $(pq|rs)=\delta_{pq}\delta_{rs}/8$.
  The ROHF transverse pair restricted from C∞v to codes `1,2`. For CIS and
  CISD, reversing the list of levels still gave closed, open, open, virtual,
  virtual and catalogue `3,1,2,0`. A rotation mixing a closed and an open
  orbital failed the level projector check. Freezing open orbitals and
  splitting the filled transverse pair in a separate RHF solve failed.
  Frozen FCI and CASCI with the same one inactive orbital gave identical
  six triplet energies; the lowest agreed with the independent pair count
  (one-body sum −10, six pairs at 1/8 hartree). A smaller CASCI retained
  the lower virtual. The count, parity and forbidden-key checks passed.

The all-types GCC Release build measured these maximum absolute
energy differences in hartree between independent symmetry-on and -off
solves. All labels were combined and sorted with multiplicities. The
summed dimensions and root counts matched the unblocked calculation:
9 determinants and 6 singlets for H3+ FCI, 18 determinants and 16 triplets
for model CIS ([`CI-EQ-110`](../derivations/ci/ci.md#ci-eq-110), two
quintets). The allowance was 64 working spacings per determinant times
the larger of one hartree and the largest absolute unblocked energy for
the two SCF, transformation and dense eigensolver paths together.

| Bits | H3+ | Linear model |
| ---: | ---: | ---: |
| 24 | 4.77e-7 | 1.43e-6 |
| 53 | 7.77e-16 | 1.78e-15 |
| 113 | 1.25e-33 | 7.70e-34 |
| 256 | 1.73e-77 | 2.42e-76 |

The Clang scratch control passed in binary32 and binary64. Each of ten
separate mutations exited 1 in binary32: replacing all truncated classes
by open, sorting catalogue codes numerically, ignoring the frozen count,
passing no inactive columns to the Fock build, gathering the highest
virtual at the CASCI cut, zeroing the triangle labels, collapsing the
linear pair, allowing open-shell freezing, skipping achieved convergence,
and accepting an unrestricted result under an RHF option. A further
mutation comparing the on spectrum to itself failed the negative control
(a one-hartree displacement of the last off root). The scratch harness
initially expected a later diagnostic for the ignored frozen count; the
first failure was already the missing gap refusal.

All configurations and builds succeeded. Each suite ran once, sequentially
with two test jobs. No timeouts. Times in seconds are shared-host elapsed
measurements, not benchmarks.

| Configuration | Selection and result | Suite | `ci-orbitals` |
| --- | --- | ---: | ---: |
| GCC Debug with sanitizers, two types | All, 343/343 | 2304.76 | 0.89 |
| Clang Release, two types | All, 343/343 | 202.78 | 0.02 |
| GCC Debug with sanitizers, all types | Excluding `^regression:`, 303/303 | 2356.81 | 3.10 |
| GCC Release, all types | All, 511/511 | 399.24 | 0.17 |

The all-types Release comparison against a fresh build of `git archive
6fa2e57` matched on 68 regression inputs (eight expected errors) and 24
samples. Compared inputs and geometry bytes, exits, stderr, stdout bytes
apart from build and work paths, `source_revision`, `started` and
`wall_time`, and names and SHA-256 hashes of 193 side-cars. No reference
values changed.

### Part D review fixes (2026-12-21)

The [typed test](../../modules/ci/tests/test_orbitals.cpp) added three
independent checks. All passed at 24, 53, 113 and 256 bits.

- **D-01.** In an orthonormal closed, open, virtual basis take the one-body
  diagonal $(-4,-1,4)$ and only $(01|01)=(21|21)=1/4$ and their permutations
  nonzero (zero-based). With occupations $(2,1,0)$ the direct terms vanish
  and exchange shifts the spin mean from the one-body diagonal by
  $(-1/8,-1/4,-1/8)$. The open exchange in
  [`ROH-EQ-001`](../formulation/scf/hartree-fock.md#roh-eq-001) and
  [`ROH-EQ-002`](../formulation/scf/hartree-fock.md#roh-eq-002) adds
  $(1/4,0,-1/4)$. The fresh solve gave $(-31/8,-5/4,29/8)$ hartree.
  The energy errors and partition canonical defect were within 32 working
  spacings at scale four, well below the closed-orbital correction.
- **D-02.** One null overlap mode left three of four columns. With
  $d_0=8\sqrt e$ the retained energies were $(-2d_0,0,4)$ hartree.
  The [metric allowance](../design/mp2.md#gates) was $128e/(1-4e)$,
  the resolution $4d_0$ and the canonical defect zero. Freezing one closed
  orbital failed at `ci.frozen_core` for the gap $2d_0$, above the unscaled
  limit but below the scaled one.
- **D-03.** For both CIS and CISD, each gathered open column had the sign
  of its label under each [M4 reflection](../design/symmetry.md#selecting-a-subgroup).
  The test reflects the Cartesian p vector about the planes normal to the
  continuous parent's y then x axes, leaving both s coefficients unchanged.
  It compares all five components with the signed column, allowing $192e$
  for unit columns, adaptation and the three-term inner product.

The Clang scratch control passed at 24 and 53 bits. Seven separate
production mutations exited 1 at 24 bits. Removing the exchange correction
and forcing unit occupations each failed the single-operator defect check.
Dropping the energy scale failed the resolution check; using retained rank
failed the metric check. Bypassing the three-level gap refusal failed the
frozen cut. Swapping only the continuous pair's rotation columns after
projection failed the reflection check with unchanged codes; reversing the
reported C∞v generator indices failed the generator-order check.

All four configurations and builds succeeded (Ninja recovered from a
premature end-of-file warning in `pi-full`). Each selection ran once, with
no timeouts. Elapsed seconds on the shared host:

| Configuration | Selection and result | Suite | `ci-orbitals` |
| --- | --- | ---: | ---: |
| `pi-dev` | All, 343/343 | 1863.94 | 0.85 |
| `pi-clang` | All, 343/343 | 269.49 | 0.02 |
| `pi-full` | Excluding `^regression:`, 303/303 | 2847.52 | 3.97 |
| `pi-full-release` | All, 511/511 | 412.17 | 0.17 |

The fix run reused the matching all-types Release archive build after
checking its sources against `git archive 6fa2e57`. A new comparison of
68 regressions (eight expected errors) and 24 samples matched input and
geometry bytes, exit codes, stderr, stdout with only the same volatile
exceptions listed above, and names and SHA-256 hashes of 193 side-cars.
No numerical normalization or reference changes.

<a id="part-e-results"></a>
## Part E results (2026-12-21)

AI assistance: Pi, GPT 6.3 astra. The [source basis](#source-fidelity)
is unchanged; this is not an external comparison. The [exact script](../../tools/symbolic/verify_ci_angular.py)
passed CI-TR-007 through CI-TR-010: one-centre s through f with symbolic
positive exponent, three rotation derivatives, spherical and trace
spectra, axial frequencies through four, both orientations, the full
256-determinant Fock space of four orbitals for the operator checks, eight
frame signs, the three model spectra, the expectation polynomial and all
four D2 multiplicities through degree eight. These are finite checks,
not proofs for arbitrary shells or electron counts.

The [verifier](../../tools/reference/ci-oracle.py) (`--angular` followed by
`test_ci_labels`) found these joint kernel dimensions for the isotropic
tensor of the [plan](#angular-momentum-checks) with coefficients 2 and 1,
zero one-body and core terms. Each generator was skew and commuted exactly
with the Hamiltonian and spin square. At zero projection the linear pair
had (energy, term, count) (1, triplet sigma−, 1), (3, singlet delta, 2),
(5, singlet sigma+, 1); two p electrons gave (1, triplet P, 3),
(3, singlet D, 5), (6, singlet S, 1). Three p electrons at projection
one half gave (3, quartet S, 1), (6, doublet D, 5), (8, doublet P, 3).
The [typed checks](../../modules/ci/tests/test_labels.cpp) passed for both
solvers, also with the second coefficient zero (constant energy within
each model). The oracle regenerated 38 source-vector comparisons per
type from full determinant bits, `Random(7300)`, including axial d rows,
a random skew matrix and a general matrix; all image entries and summed
squared norms matched exactly. No fixture is stored.

### Angular calibration

GCC optimized scratch measurements, MPFR at 256 bits. Each triple is
angular tolerance, generator allowance, maximum generator defect. The
transverse p pair uses a line along (1,2,3), four retained functions;
the atom uses three Cartesian p functions, or six functions including a
spherical d shell above a closed s orbital in the [SCF test](../../modules/ci/tests/test_orbitals.cpp).
The last column gives maximum absolute errors in the squared observables
for the linear and atomic p models respectively.

| Bits | Linear | Atomic p | Atomic s and d | Value errors |
| ---: | --- | --- | --- | --- |
| 24 | 2.76214e-3, 1.52588e-5, 8.532e-8 | 5.52427e-3, 2.28882e-5, 0 | 1.65728e-2, 1.37329e-4, 1.784e-6 | 4.768e-7, 9.537e-7 |
| 53 | 1.19209e-7, 2.84217e-14, 1.195e-17 | 2.38419e-7, 4.26326e-14, 0 | 7.15256e-7, 2.55795e-13, 3.263e-15 | 8.882e-16, 1.776e-15 |
| 113 | 1.11022e-16, 2.46519e-32, 5.447e-34 | 2.22045e-16, 3.69779e-32, 0 | 6.66134e-16, 2.21867e-31, 9.435e-34 | 1.541e-33, 1.541e-33 |
| 256 | 3.32480e-38, 2.21086e-75, 9.771e-77 | 6.64960e-38, 3.31629e-75, 0 | 1.99488e-37, 1.98977e-74, 8.462e-77 | 3.454e-76, 2.764e-76 |

The [reviewed thresholds](../design/ci.md#thresholds) were retained.
Equality at the angular limit passed, twice the limit gave null with the
value preserved, and a tolerance of one quarter suppressed assignment.
The three-root sigma test distinguished a gap equal to the width from
twice the width under truncation and retained the splitting without
truncation. The final-group tests used explicit M4 sign subgroups for
partial p and pi occupations, not application-level automatic descent.
D3h gave `R1.4` for the isolated totally symmetric root and null for the
decomposable pair; requesting only one block suppressed the restriction.

In scratch Clang builds, the typed, orbital and oracle controls passed.
Ten individual mutations exited 1: changing one shell derivative sign
(symmetric part), skipping the level square (missing axial refusal),
reading the image instead of the source block (image entry), quadrupling
the acceptance tolerance (outside tolerance), suppressing the axial
consistency check (missing C2 refusal), disabling the cluster rotation
(null complete multiplet), excluding equality at the cluster width and
labelling a cut (both cluster boundary), printing J for K (atomic string)
and inverting the decomposition test (unique versus decomposable).

The non-regression suites passed once each: 229 tests each in `pi-dev`
and `pi-clang`, 306 each in `pi-full` and `pi-full-release`. Against a
Release build of `git archive 61d2b2f` with matching settings, all 68
regression and 24 sample inputs matched, including eight expected errors.
Exit status, stderr, stdout (with the same volatile exceptions as part D)
and names and SHA-256 hashes of all 193 side-cars agreed.

<a id="part-e-follow-up"></a>
### Part E follow-up (2026-12-22)

AI assistance: Pi, GPT 6.3 astra. These are new measurements for the
[additional acceptance plan](#angular-momentum-checks), not the earlier
expectation errors. A scratch copy of the GCC full Release build's CI
sources logged the actual full-block residual and route limit at final
assignment. The [linear and atomic p tests](../../modules/ci/tests/test_labels.cpp)
used split and constant interactions; the [d test](../../modules/ci/tests/test_orbitals.cpp)
used the re-adapted five-column shell alone. Per path and precision there
were 9 accepted linear vectors (including the isolated delta), 36 accepted
atomic p vectors and 6 accepted d vectors. Cut nonsingletons are excluded.
Each entry is maximum accepted $\rho$ on dense / Davidson, followed by the
common $\tau_{\mathrm{ang}}$. Bits are working precision, including MPFR at 256.

| Bits | Linear $\pi^2$ | Atomic $p^2,p^3$ | Atomic $d^2$ complete |
| ---: | --- | --- | --- |
| 24 | 3.372e-7 / 3.372e-7; 2.762e-3 | 8.760e-7 / 6.743e-7; 5.524e-3 | 7.020e-6 / 7.020e-6; 1.657e-2 |
| 53 | 6.280e-16 / 6.280e-16; 1.192e-7 | 4.804e-15 / 1.884e-15; 2.384e-7 | 7.243e-15 / 7.243e-15; 7.153e-7 |
| 113 | 5.447e-34 / 5.447e-34; 1.110e-16 | 2.179e-33 / 2.179e-33; 2.220e-16 | 9.514e-33 / 9.514e-33; 6.661e-16 |
| 256 | 4.885e-77 / 4.885e-77; 3.325e-38 | 1.954e-76 / 2.539e-76; 6.650e-38 | 9.386e-76 / 9.386e-76; 1.995e-37 |

Rejected $d^2$ singleton, one root returned with null name and number on
both paths (identical at the precision shown):

| Bits | $v$ | $\rho$ | $\tau_{\mathrm{ang}}$ |
| ---: | ---: | ---: | ---: |
| 24 | 11.999998 | 8.485280 | 1.6572814e-2 |
| 53 | 12.000000000000004 | 8.48528137 | 7.1525574e-7 |
| 113 | 12.00000000 | 8.48528137 | 6.6613381e-16 |
| 256 | 12.00000000 | 8.48528137 | 1.9948801e-37 |

The complete block gave one `S_g`, two `D_g` and three `G_g`. The direct
boundary check accepted equality and rejected twice the angular limit
before a would-be character inconsistency. No threshold changed. With
$h_{11}=\sqrt e$ on the second linear orbital (zero-based index), the
unrotated double occupations passed at zero and $2\sqrt e$ hartree;
rotation failed the **Hamiltonian** residual check on both paths.

In the one-electron D3h fixture the cap gave codes 2, 0 at energies 0, −1
in caller order. Dense returned bound 0 for code 0 and labels null, `R1.4`;
Davidson returned bound −1 and two nulls. Restoring the third root gave
`R1.4` below the decomposable pair on both paths. The independent width
check used the residual branch of the global width, including a bound
from an absent code. Unknown or absent coverage suppressed assignment.

Scratch Clang controls (`test_ci_labels`, `test_ci_orbitals`, binary32 and
binary64) exited 0. Each separate mutant compiled and exited 1:

| Change | Test | Failure |
| --- | --- | --- |
| Project with C instead of SC | labels | radial atomic square defect 1.924501 versus 4.57764e-5 |
| Drop source table validation only | labels | missing incomplete replacement tables refusal |
| Drop renewed Hamiltonian limit only | labels | missing angular residual refusal |
| Skip angular eigenvector gate | orbitals | mixed d square singleton labelled |
| Reject angular residual equality | labels | angular residual boundary before consistency |
| Bypass block coverage | orbitals | incomplete or decomposable E pair |
| Discard dense omitted bound | orbitals | restored coverage bound |
| Keep last instead of first omitted spin energy | labels | first omitted matching spin |
| Accept coverage equality | orbitals | coverage equality |
| Mark capped Davidson exhausted | orbitals | spin spectrum exhaustion |

Follow-up QA (not the preceding part E run): configure and build succeeded
in order, one non-regression CTest run per tree, two test jobs, one
OpenBLAS thread. No retries or timeouts. The registered angular oracle
and symbolic checks passed in each tree.

| Tree | Passed / run | Suite seconds | Labels / orbitals seconds |
| --- | ---: | ---: | ---: |
| `pi-dev` | 229 / 229 | 3825.78 | 0.49 / 1.59 |
| `pi-clang` | 229 / 229 | 162.82 | 0.01 / 0.02 |
| `pi-full` | 306 / 306 | 2269.75 | 0.74 / 5.96 |
| `pi-full-release` | 306 / 306 | 268.10 | 0.03 / 0.35 |

Separately, all 68 regression and 24 sample inputs matched the verified
Release archive build of `61d2b2f` with matching options and MPLAPACK
`f1575f6`. The eight expected errors matched. Exit status, stderr, stdout
and names and SHA-256 digests of 193 side-cars agreed, normalizing only
`source_revision`, `started`, `wall_time` and build/work roots. No numeric
exceptions, including SCF and MP2. No regression CTests were run.

<a id="part-f-results"></a>
## Part F results (2026-12-22)

Review acceptance criteria: test exact-fit and one-byte-short block budgets
for unequal spin tables and a larger angular image, plus a dense refusal at
2 MiB. Check signed normalized H2 coefficients and HF-relative energies,
active counts with a frozen pair, and the empty active space. Require exact
nearest-even recovery of every allowed integral, including rejection of an
adjacent value with a fresh digest. Exercise publication against a competing
creator, failed output, non-success archives, scalar spelling and separate
CI and MP2 range diagnostics.

The [executable tests](../../apps/ci/tests/test_ci.py) exercise the
[CLI contract](../design/ci.md#executable-contract). In the focused Debug
sanitizer contract check the symmetry-off ten-H CISD case refused 2 MiB at
`ci.memory_mib`; at 3 MiB it reached the deliberate one-iteration Davidson
limit (`not_converged`). The two spins share a table. Of 252 strings per
spin, 126 require replacements, each with 25 off-diagonal singles and 210
pairs. The table constructor checks predicted entry counts against enumeration.

- H2: the frozen pair left one spin state with core energy agreeing with
  HF within 32 binary64 spacings at one. CASCI with just the occupied
  orbital returned occupation `2`. The two CIS projections tested gave
  `sigma_u+` with spin-squared expectations within the reported tolerance
  of 0 and 2. Replaying the expanded CISD input after removing the original
  SCF archive reproduced `input`, `results`, `thresholds` and `warnings`
  for binary32/64/128 and MPFR at 320 bits.
- For the N quartet reference, the doublet calculation returned five `D_u`
  and three `P_u` roots; every spin and angular value passed its reported
  gate. The cut Be cluster kept values but no names or numbers. Equilateral
  H3+ had two empty codes; with one root per label dense gave null and
  `R1.4`, Davidson two nulls, as required by the coverage rule.
- The [test reader](../../apps/ci/tests/roundtrip.py) decoded the side-cars
  independently, enumerated ordered tuples and compared all reconstructed
  slots, counts, header and digest. The [rational oracle](../../tools/reference/ci-oracle.py)
  formed the Hamiltonian and bracketed the spin-selected energies. The H2
  singlet and negative-projection triplet passed in all four types. Corrupting
  either side-car was rejected. Wrong indices, a changed sign and a duplicate
  record were rejected even with recalculated file digests.

Scratch Clang controls passed all four groups; each of 15 individual
mutations failed its group:

| Group | Detected changes |
| --- | --- |
| Contract | Accept negative leading count; wrong UHF kind; omit dense integral or shared table charge (both reached iteration exhaustion at 2 MiB); ignore frozen core |
| Labels | Drop spin squared or full label after the first root; mark incomplete blocks exhausted; omit empty-block evidence |
| Replay | Drop CI thresholds from the echoed input |
| Round trip | Drop two-body descriptor; interchange middle integral indices; negate values; collapse orbital codes to 1; accept malformed files unconditionally in the reader |

One non-regression suite per configuration, sequential builds with four
jobs, two CTest jobs and one OpenBLAS thread. Times are elapsed seconds on
a shared host, not benchmarks. No timeouts.

| Tree | First pass | Suite seconds | Contract / replay / labels / round trip seconds |
| --- | ---: | ---: | ---: |
| `pi-dev` | 232/233 | 936.30 | 10.98 / 1.67 / 2.01 / 1.88 |
| `pi-clang` | 233/233 | 137.55 | 0.46 / 0.12 / 0.14 / 0.18 |
| `pi-full` | 310/310 | 2167.34 | 12.26 / 5.12 / 2.32 / 4.58 |
| `pi-full-release` | 310/310 | 552.91 | 0.50 / 0.31 / 0.15 / 0.35 |

The Debug policy failure was a missing explicit converter input anchor;
`repository-policy` alone passed after repair (6.68 s). The first Debug
build exposed an include-order dependency on the MiB constant, and Clang
rejected mixed signedness in a workspace byte sum. Both builds passed after
fixes; the focused Debug contract also passed after the checked sum change
(10.64 s). No suite was repeated.

Against a matching all-type Release archive of `3d21154`, all 68 regression
and 24 sample inputs matched (including eight errors, 36 SCF and 14 MP2
inputs). Compared exit status, stderr, stdout bytes except `source_revision`,
`started`, `wall_time` and build/work roots, and the names and SHA-256
digests of 193 side-cars. No numerical exceptions. No regression CTests or
external comparisons were run.

<a id="part-f-review"></a>
### Part F review fixes (2026-12-22)

The preceding suite and comparison figures are for the initial implementation.
Focused scratch controls for the fixes passed with all four real types enabled:

- The [planner](../../apps/ci/tests/test_plan.cpp) accepted exact fits and
  refused one byte less. The unequal-spin case uses nine determinants, two
  roots and two tables. A one-determinant block has a nine-determinant XOR
  image, making the angular phase decisive. Seven separate s shells on Be
  (binary64, 135 roots, dense FCI) were refused at 2 MiB.
- The [contract](../../apps/ci/tests/test_ci.py) checked H2 signed weights
  against the RHF diagonal and both relative energies against HF subtraction.
  LiH at 3 bohr with one frozen pair exported five orbitals and two electrons;
  the occupied active pair restored the RHF diagonal and the spin-selected
  energy passed the independent oracle. H2 CASCI(0,0) exported just the core
  for all enabled types. The reader rounds allowed decimals and MPFR source
  decimals independently to nearest even using rationals. The forbidden-slot
  tolerance is unchanged.
- The [writer test](../../modules/io/tests/test_sidecar.cpp) preserved the
  competing file created after streaming began, with no temporary left.
  The converter rejected a dangling link, returned `io_failure` for a
  300-character basename and reported a failed stdout flush on stderr with
  exit 1. [Synthetic overflow](../../modules/posthf/tests/test_transform.cpp)
  distinguished the CI and MP2 diagnostics at slot 1, column 0, AO 0.

Each scratch mutation below failed a focused check:

| Check | Changes detected separately |
| --- | --- |
| One byte short | Omit beta table, angular workspace, dense spin image or root value and residual arrays |
| Writer and converter | Rename instead of exclusive publication; converter using ordinary commit; restore throwing status probe; suppress flush refusal; skip source success check |
| Root and input contracts | Total for relative energy; zero coefficients; accept arbitrary complex suffixes as known |
| Transformation | Use the MP2 context for active integrals |
| Export and reader | Total electron count for frozen LiH; one-spacing acceptance (adjacent binary64 value toward zero with recomputed digest); reject empty orbital list at zero; allow it at positive size; truncate instead of nearest even |

After the fixes, each configure and build passed. One non-regression suite
per configuration passed without retries or timeouts (sequential trees,
four build jobs, two CTest jobs, one OpenBLAS thread):

| Tree | Passed | Elapsed seconds |
| --- | ---: | ---: |
| `pi-dev` | 234/234 | 1064.55 |
| `pi-clang` | 234/234 | 145.89 |
| `pi-full` | 311/311 | 2030.65 |
| `pi-full-release` | 311/311 | 260.95 |

The separate all-type Release comparison against `3d21154` again matched
68 regression inputs and 24 sample inputs, including eight expected errors
and 193 side-cars, under the byte and digest checks above. No regression
CTest, external comparison or milestone closure was included in part F.

<a id="part-g-results"></a>
## Part G runs and manual review (2026-12-22)

The [M7 regressions](../../regressions/M000007/README.md) passed 34/34
in `pi-dev` (89.58 s) and 36/36 in `pi-full-release` (6.83 s). In the
latter tree the water precision tests took 0.28, 0.24, 1.19 and 3.26 s
respectively in binary32/64/128 and MPFR-256, including startup, archive
validation and comparison. No product code changed. The cumulative
regression run is reserved for closure.

Original single-pass CTest wall costs on the shared host (two jobs, one
BLAS thread; contemporaneous load unavailable): `ci-fci-water-off` and
`ci-fci-o2-singlet` took 59.769 and 31.8473 s in `pi-dev` (Debug with
sanitizers), 1.29584 and 0.753817 s in `pi-full-release`. The Release
maximum was 3.26476 s for `ci-precision` MPFR-256.

The [manual](../manual/README.md) review checked all 17 pages against the
interfaces, including 779 input paths in the source audit. Installed the
all-types Release build to a scratch prefix. Ran all ten programs and
all 31 sample inputs in writable copies, including the seven [new examples](../../samples/M000007/README.md),
file and stdin conversion, the water walkthrough, NumPy side-car reads,
restart and archived replay, named and inline basis examples, subgroup
requests, fixed occupations, the isotope override and expected failures.
The cc-pVDZ water cost example reproduced 10/17/33/70 iterations; the
symmetric STO-3G optimization reproduced 4/9/13/18 evaluations in the
same type order. A scratch driver initially failed to recognize the digit
in the MP2 executable name; resumed at the first MP2 input after correcting
that driver. No sample calculation failed.

As in [M6](mp2.md#part-e), used the four configured trees, supplied locale
and installed Release programs instead of literal example build paths.
Did not repeat the guide's environment setup, opt-in long run or separate
label selections. The single-case precision run was covered by CTest;
the cumulative command was deliberately not run in this part. The markers
record the interface and example review, not milestone approval.

One non-regression suite per configured tree, four build jobs, two CTest
jobs and one OpenBLAS thread. `pi-dev` (963.55 s) and `pi-clang` (156.38 s)
each passed 239/241 on first run: both had configured with the two old
sample-reader usage expectations. Added `--ci` to both exact expectations
and ran just those corrected CMake test commands against each existing
reader; all four passed. `pi-full-release` passed 318/318 in 302.10 s
and `pi-full` passed 318/318 in 2605.53 s, both including the corrected
usage tests. No timeouts, skipped tests or full-suite retries.

<a id="part-g-fix"></a>
### Part G review and fix (2026-12-22)

Pi (OpenAI GPT-6.3 Astra) reviewed and repaired the checks. The prose
corrections above follow the independent reading, not new implementation
work. In particular the [single replacement](../derivations/ci/ci.md#det-eq-103)
uses the adjoint in the bra. A [six-count sector](../derivations/ci/ci.md#ci-eq-102)
is rotation invariant, not necessarily spin complete; the [level filters](../formulation/ci/ci.md#ci-eq-004)
retain whole configurations at fixed projection and label. No equation,
product, reference or numerical budget changed.

**G-01, regression.** Review reproduced an exact `roots[2][2]` failure
on a computed spin even though every typed comparison passed. With the
[assigned-spin check](../design/regression-harness.md#ci-spin-check), a
separate binary64 `ci-cis-water-triplet` run passed in 7.985 s wall.
Provenance confirmed OpenBLAS 0.3.32 Nehalem (`OPENBLAS_CORETYPE=Nehalem`)
against Haswell in the archive. Zero-based root 2 gave 0.9999999999999998
versus 1.0000000000000002, with absolute squared-spin change 8.88178e-16.

Scratch `run_one` replays accepted unchanged results, last-bit triplet
rounding and tiny negative singlet spin. They rejected missing, null,
wrong and opposite-branch assignments, changed expectation, individually
near-target but mutually inconsistent values, a wrong spin with enlarged
live threshold, multiplicity and projection changes. Binary128 and MPFR-256
strings passed unchanged and with tiny signed perturbations; $x=t$, $q=0$
failed since $t(t+1)>t$. H2 energy failed both the spectrum and typed gates;
full label, angular expectation and a single changed converter byte each
failed their own check. Unchanged export passed.

**G-02, external rerun.** One full [offline comparison](#external-ci) with
`pi-full-release`, revision `a1a14591c8803fe703fe6b01d5c27bb8af7ca38c-modified`,
PySCF 2.15.1, NumPy 2.5.5, binary64, CODATA2022, one thread and the same
inputs, solver settings and gates passed in 206.332 s wall (one-minute
load 23.64 to 22.30). All solves converged. Maximum absolute mapped overlap
and kinetic differences were 5.56e-16 and 1.07e-14 (rounded up); maximum
occupied and inactive projector distances were 1.65e-12 and 5.98e-13.
Signed differences in hartree (MahoQC minus PySCF), recorded separately
from the clean producer:

| Comparison | HF | CI or file |
| --- | ---: | ---: |
| Water FCI | −2.2737367544323206e-13 | −3.126388037344441e-13 |
| N FCI | −3.552713678800501e-14 | −4.263256414560601e-14 |
| O2 FCI | +4.547473508864641e-13 | +5.684341886080801e-13 |
| Water CISD | −2.2737367544323206e-13 | −2.1316282072803006e-13 |
| Water CASCI | −2.2737367544323206e-13 | −2.2737367544323206e-13 |
| FCIDUMP | — | −2.842170943040401e-14 |

For each water CIS target the HF difference was −2.2737367544323206e-13.
Both complete sorted ten-element excitation difference vectors reproduced
**every signed entry** of the [singlet and triplet table](#external-ci)
above at the precision printed (largest magnitude 8.881784197001252e-13).

The pre-fix comparator accepted an actual triplet substituted for the
singlet (review, exit 0). A scratch launcher repeated just this substitution,
leaving the comparator request intact. The genuine triplet JSON and both
arrays (digests checked) now gave `native CI target mismatch: multiplicity`,
exit 1 before external selection. Separate mutations of method, projection,
root count and the last root's expectation, assigned branch and unit failed
with the corresponding diagnostics.

**G-03, timing.** Focused GCC 15.2.0 Release run on a shared Intel Core
i5-9600 at 3.10 GHz, nice 19, two CTest jobs, one BLAS thread, one-minute
load 21.74 before and 23.31 after: `ctest -R '^regression:ci-'` passed
36/36 in 301.01 s without timeout or retry. Wall seconds above 30:
`ci-fci-water-off` 56.67, `ci-fci-o2-singlet` 39.25, `ci-o2-rohf-singlet`
35.75, `ci-precision` binary128 57.23 and MPFR-256 115.96. The runner
also warned about wall time for declared `fast` cases. Neither parallel
pass measures the [Release classification](../design/regression-harness.md#measuring-the-speed)
(maximum of three serial CPU times, 10 s boundary). Keep the declared
`fast` labels separate from the [roughly 30 s default target](README.md#test-run-time)
in every configuration and opt-in `long` checks. The cumulative run and the
owner's exception are in the [closure run](#closure-run); no coverage or
timeout changes.

<a id="closure-run"></a>
### Closure run (2026-12-22)

All default tests, the cumulative M0–M7 regressions included, ran on the part G
tree with `ctest -j2`, nice 19 and one BLAS thread, one configuration after
another on the shared six-core host. No test failed, was skipped, timed out or
was repeated. The repository, document, sample and regression-file checks
passed before the run. Only prose and one comment in the offline comparator
changed afterwards.

| Configuration | Passed / total | Regressions | Suite wall time (s) |
| --- | ---: | ---: | ---: |
| GCC Debug with sanitizers, two types (`pi-dev`) | 392/392 | 151 | 6627.25 |
| Clang Release, two types (`pi-clang`) | 392/392 | 151 | 566.63 |
| GCC Debug with sanitizers, all types (`pi-full`) | 562/562 | 244 | 5569.41 |
| GCC Release, all types (`pi-full-release`) | 562/562 | 244 | 514.83 |

The opt-in `long` checks are not registered in these trees and were not part
of this run.
They passed separately in the manually started
[CI run 51038649001](https://github.com/nakatamaho/mahoqc/actions/runs/51038649001)
of `b35e94c` (19/19), before the later [dense-path fix](#dense-backend-fix), and
were not repeated after it.

**Owner dispositions, 2026-12-22.** The owner accepted the build
substitutions recorded in the [manual review](#part-g-results) and the one-pass
Release timings in place of the three-run
[speed calibration](../design/regression-harness.md#measuring-the-speed) for
the M7 regression cases.

**Timing exception.** Other work used most of the processors: sampled
one-minute loads were between 4.5 and 20.8, and at times a test received 10 to
20 % of one core. On 2026-12-22 the owner accepted every test above the
[roughly 30 s target](README.md#test-run-time) in this run as an exception
because of that load. No case was shortened, relabelled or dropped. The table
lists every test above 30 s in at least one configuration, with CTest wall
seconds in all four; bold marks the values above 30 s and a dash a test not
registered in that configuration. These are times under load, not
[speed classifications](../design/regression-harness.md#measuring-the-speed).

| Test | `pi-dev` | `pi-clang` | `pi-full` | `pi-full-release` |
| --- | ---: | ---: | ---: | ---: |
| `scf-symmetry-split-24` | **2991.51** | 28.61 | **1885.96** | 26.28 |
| `scf-symmetry-split-53` | **2976.38** | **30.49** | **1860.05** | 27.10 |
| `scf-symmetry-benzene-53` | **921.78** | 11.97 | **298.27** | 9.08 |
| `scf-symmetry-benzene-24` | **883.52** | 8.33 | **296.72** | 6.75 |
| `regression:sym-rhf-ethylene:mpfr-256` | — | — | **281.60** | 13.76 |
| `scf_gradient-typed-mpfr-512` | — | — | **263.91** | 24.66 |
| `regression:scf-rhf-water-ccpvdz:mpfr-256` | — | — | **260.83** | **32.36** |
| `frequencies-uhf-oh-sto3g` | **253.54** | 1.93 | **30.40** | 1.54 |
| `scf-symmetry-molecules-512` | — | — | **248.99** | **36.59** |
| `scf-symmetry-restart-256` | — | — | **210.57** | 5.67 |
| `scf_gradient-executable-contract-mpfr-256` | — | — | **208.06** | 4.51 |
| `scf-symmetry-restart-512` | — | — | **206.83** | 10.14 |
| `scf_gradient-executable-invariance-mpfr-256` | — | — | **206.78** | 8.95 |
| `scf_gradient-executable-references-mpfr-256` | — | — | **203.69** | 13.22 |
| `optimize-executable-water-binary128-113` | — | — | **198.25** | 28.93 |
| `optimize-executable-open-shell-binary64-53` | **197.75** | 2.28 | 26.82 | 1.28 |
| `scf-symmetry-molecules-256` | — | — | **197.30** | 17.85 |
| `symmetry-focused-256` | — | — | **192.03** | 6.86 |
| `regression:sym-detect-icosahedron:mpfr-256` | — | — | **178.50** | 12.05 |
| `symmetry-focused-512` | — | — | **177.01** | 9.77 |
| `scf_gradient-typed-mpfr-256` | — | — | **171.54** | 12.29 |
| `regression-tools-tests` | **97.90** | **151.69** | **33.19** | 28.03 |
| `symmetry-species-poly-53` | **150.32** | **30.68** | 29.24 | 25.23 |
| `optimize-executable-ammonia-binary32-24` | **148.76** | 1.48 | 26.65 | 1.55 |
| `scf_gradient-executable-references-631g-binary128-113` | — | — | **127.36** | 13.51 |
| `optimize-executable-ammonia-binary64-53` | **100.48** | 4.68 | **125.46** | 2.95 |
| `regression:ci-fci-water-off:binary64` | **122.71** | 6.29 | **104.46** | 2.38 |
| `optimize-executable-water-binary64-53` | **82.13** | 2.95 | **107.36** | 2.60 |
| `ci-executable-contract` | **99.10** | 1.22 | 21.60 | 0.87 |
| `regression:opt-rhf-water-sto3g:binary64` | **92.63** | 1.33 | 17.88 | 1.02 |
| `optimize-executable-open-shell-binary32-24` | **91.79** | 1.33 | 23.43 | 0.88 |
| `symmetry-requests-24` | **89.87** | 0.74 | 21.33 | 0.95 |
| `regression-files` | **87.96** | 23.38 | 16.44 | 21.71 |
| `symmetry-species-poly-24` | **87.18** | 25.79 | 28.48 | 25.00 |
| `symmetry-species-axial-53` | **87.14** | 21.73 | 22.19 | 15.99 |
| `symbolic-derivative-integrals` | **84.26** | 29.47 | 16.57 | 21.85 |
| `regression:freq-uhf-oh-sto3g:binary64` | **83.51** | 1.42 | 17.50 | 1.07 |
| `scf_gradient-executable-invariance-binary32-24` | **81.01** | 1.04 | 19.56 | 1.04 |
| `regression:ci-fci-o2-singlet:binary64` | **80.69** | 3.46 | **50.50** | 1.16 |
| `scf_gradient-executable-invariance-binary64-53` | **77.95** | 1.19 | 21.24 | 1.18 |
| `scf_gradient-executable-references-631g-binary64-53` | **77.17** | 2.83 | **41.10** | 2.37 |
| `regression:freq-rhf-water-sto3g:binary64` | **70.74** | 2.46 | **33.99** | 1.63 |
| `scf_gradient-executable-references-631g-binary32-24` | **70.05** | 2.30 | **44.84** | 2.33 |
| `optimize-executable-contract-mpfr-256` | — | — | **65.12** | 2.95 |
| `frequencies-rhf-water-sto3g` | **62.54** | 2.13 | **32.83** | 1.71 |
| `symmetry-species-axial-24` | **60.31** | 18.26 | 28.39 | 14.65 |
| `optimize-executable-water-binary32-24` | **56.25** | 1.10 | 25.77 | 1.32 |
| `mp2-executable-contract` | **54.54** | 1.35 | 11.43 | 0.59 |
| `regression:ci-precision:mpfr-256` | — | — | **52.41** | 5.78 |
| `regression:ci-fci-water-core-off:binary64` | **51.40** | 1.64 | 18.87 | 0.45 |
| `regression:integrals-h2-inline-f:binary32` | **50.97** | 4.11 | 10.59 | 3.35 |
| `regression:integrals-water-ccpvdz:binary64` | **50.46** | 7.73 | 13.27 | 5.61 |
| `frequencies-boundaries` | **49.21** | 1.09 | 22.87 | 1.83 |
| `optimize-executable-open-shell-binary128-113` | — | — | **45.77** | 13.42 |
| `scf-rohf-executable-binary64-53` | **44.85** | 3.33 | 12.00 | 2.78 |
| `optimize-executable-contract-binary64-53` | **43.84** | 1.02 | 11.11 | 0.57 |
| `scf-symmetry-restart-53` | **43.42** | 1.59 | 22.66 | 1.25 |
| `regression:scf-rhf-water-631g:mpfr-256` | — | — | **40.31** | 3.44 |
| `optimize-executable-small-mpfr-256` | — | — | **39.21** | 2.37 |
| `regression:opt-uhf-oh-sto3g:binary64` | **39.05** | 0.72 | 7.61 | 0.48 |
| `symmetry-ao-shells-24` | **39.03** | 3.38 | 7.40 | 1.96 |
| `symbolic-hermite` | **38.71** | 10.87 | 8.09 | 9.82 |
| `regression:integrals-znh-sto3g:binary32` | **38.51** | 5.50 | 13.03 | 3.83 |
| `executable-output-directory` | **38.30** | 0.62 | 5.11 | 0.32 |
| `regression:ci-precision:binary64` | **38.23** | 3.09 | 9.25 | 0.45 |
| `symbolic-boys` | **36.65** | **38.08** | 7.12 | 6.60 |
| `ci-oracle-hamiltonian` | **37.54** | 4.02 | 22.89 | 3.88 |
| `regression:ci-fci-o2-zero:binary64` | **37.02** | 1.27 | 7.98 | 0.26 |
| `mp2-executable-replay` | **36.48** | 0.65 | 9.99 | 0.73 |
| `regression:ci-fci-water:binary64` | **36.22** | 1.62 | 8.71 | 0.34 |
| `regression-cmake-tests` | **35.61** | 13.11 | 9.55 | 9.48 |
| `frequencies-contract-mpfr` | — | — | **35.52** | 2.39 |
| `frequencies-contract-binary32` | **33.15** | 0.45 | 4.19 | 0.31 |
| `scf-executable-binary64-53` | **32.89** | 2.01 | 17.92 | 1.17 |
| `scf-symmetry-molecules-53` | **32.67** | 1.00 | 9.09 | 0.48 |
| `repository-policy` | **31.10** | 13.16 | 6.92 | 7.55 |
| `integrals-derivatives-hostile-environment` | 21.13 | 0.57 | **30.03** | 1.68 |

<a id="dense-backend-fix"></a>
### Dense residuals and the BLAS kernel (2026-12-22)

AI assistance: Pi, Claude Opus 5.6 (fix and, in a separate session, review).

**Failure.** GitHub CI run 51038626021 failed `regression:ci-precision:binary32`
in four jobs (`checks` with GCC, `clang`, and the all-type GCC builds `full`
and `full-release`) and passed everything else, with fresh dense
residuals up to 6.54e-5 against the limit $\tau_r=5.13\times10^{-5}$ hartree.
The [closure run](#closure-run) above had passed this case in all
four local configurations. That result was correct but covered one processor:
OpenBLAS chooses its kernels at run time and all four used the same ones, with
a residual of 4.09e-5, already 80 % of the limit. Setting
`OPENBLAS_CORETYPE=Nehalem` reproduces the failure locally.

**Cause.** The case has 133 determinants and a root at −75.01 hartree. The
dense path diagonalized and checked the matrix with its constant part, so
roundoff scaled with the total energy: $\tau_r$ is only about six times that
energy times the working spacing. Scratch instrumentation evaluated the same vectors in
binary64. Over seven kernels the unshifted vectors had true residuals of
2.13e-5 to 3.52e-5, and evaluating the residual in binary32 added errors of
2.43e-5 to 3.60e-5. Both parts matter, and both come from the constant.

**Fix.** The dense path subtracts the Davidson shift throughout and returns the
Rayleigh quotient of the final image ([design](../design/ci.md#dense-shift)).
No limit, tolerance, input or comparison changed.

`ci-precision` in binary32, residual in $10^{-5}$ hartree (limit 5.13):

| Variant | Prescott | Core2 | Penryn | Sandybridge | Nehalem | Haswell | Zen |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Before | 2.70 | 3.73 | 3.81 | 3.77 | **5.92** | 4.09 | 4.09 |
| Shift only | 0.77 | 0.95 | 1.45 | 0.13 | 0.45 | 0.40 | 0.40 |
| Shift at mid-spectrum | 1.94 | 4.83 | 2.08 | 3.27 | 2.01 | 3.69 | 3.69 |
| Shift and Rayleigh quotient (adopted) | 0.14 | 0.24 | 0.29 | 0.09 | 0.14 | 0.12 | 0.12 |
| Binary64 residual of the adopted roots | 0.77 | 1.42 | 1.90 | 0.31 | 0.55 | 0.63 | 0.63 |

The other water and O2 inputs, OH, ammonia and the atoms were run in scratch
in binary32 on the same seven kernels (no integral output; the rotated water geometry,
because axis-aligned water can hit the [contraction range guard](#contraction-range-guard)
in binary32, before and after this fix). Entries are maxima over roots and kernels in hartree; parentheses
count the kernels on which at least one root exceeded the limit.

| Case | Before | After, reported | After, binary64 |
| --- | ---: | ---: | ---: |
| `ci-precision` | 5.92e-5 (1) | 2.91e-6 | 1.90e-5 |
| `ci-casci-water` | 4.42e-5 (0) | 6.06e-7 | 6.10e-7 |
| `ci-cis-water` | 5.43e-5 (4) | 9.85e-6 | 1.24e-5 |
| `ci-cis-water-triplet` | 5.20e-5 (2) | 1.03e-5 | 1.30e-5 |
| `ci-cisd-water` | 5.37e-5 (1) | 2.53e-6 | 3.14e-6 |
| `ci-fci-water-core` | 3.17e-5 (0) | 6.93e-7 | 4.21e-6 |
| `ci-fci-o2` | 1.66e-4 (6) | 2.88e-6 | 1.08e-5 |
| `ci-fci-o2-zero` | 2.35e-4 (7) | 4.63e-6 | 5.06e-6 |
| `ci-fci-o2-singlet` | 3.68e-4 (7) | 9.11e-6 | 1.49e-5 |
| `ci-o2-rohf` | 1.72e-4 (7) | 1.44e-5 | 1.04e-5 |
| `ci-o2-rohf-cisd` | 3.14e-4 (7) | 4.36e-6 | 5.44e-6 |
| `ci-o2-rohf-singlet` | 1.58e-4 (7) | 1.35e-5 | 7.77e-6 |
| `ci-ohrohf-cisd` | 3.88e-5 (0) | 1.59e-6 | 9.15e-6 |
| `ci-cis-ammonia` | 6.88e-5 (5) | 8.75e-6 | 9.39e-6 |
| `ci-fci-carbon` | 1.91e-5 (0) | 4.45e-7 | 3.83e-7 |
| `ci-fci-carbon-singlet` | 1.33e-5 (0) | 5.35e-7 | 3.85e-7 |
| `ci-fci-nitrogen` | 0 (0) | 0 | 2.91e-7 |
| `ci-fci-water-core-off` | 2.55e-5 (0) | 6.12e-7 | 3.64e-6 |
| `ci-fci-water-off` | 1.25e-4 (3) | 2.71e-6 | 1.52e-5 |

All 133 runs succeed. The largest reported residual, 1.44e-5, is 3.5 times
below the limit. With the shift alone the largest was 2.64e-5
(`ci-cis-water`, Nehalem), short of the required factor of two: core-excited
roots lie about 20 hartree above the shift, and the eigensolver's value error
follows the width of the spectrum.

**Limitation.** The quotient and the residual use the same image, so the
reported norm omits the part of its roundoff that is parallel to the vector.
This does not apply to roots rotated by the angular resolution, whose residual
uses a new image.
The binary64 column includes that part; it was taken before the angular
resolution, which rotates some roots of the O2 and atom cases. Its maximum, 1.90e-5, is still 2.7
times below the limit. The independent review repeated this evaluation on the
final vectors and energies, after angular resolution: at most 2.06e-5 over the
same inputs and kernels, 2.5 times below the limit.

**Tests.** `common_offset` in the [typed test](../../modules/ci/tests/test_solver.cpp)
places an open chain with unit hopping on a common diagonal of
$-4\tau_r/e$ hartree (−1722 in binary32) and compares all roots with the
analytic spectrum. The reported residuals must stay below half the limit. The
same matrix diagonalized and checked without a shift must exceed the limit: in
binary32 it gives 2.79e-4 against 1.62e-6 for the solver. The former solver is
refused with a residual of 1.15e-3 (Prescott) or 1.98e-3 (Haswell, Nehalem). A ring of the same sites has degenerate
pairs and checks order and quotient. The part C control at −1000 hartree
([above](#part-c-fix)) no longer fails, as intended; the
refusal at the default limit is now tested with couplings scaled by $2^{18}$,
which no shift removes. The typed test passes on all seven kernels.
`ci-precision-nehalem` repeats the failing pair on the failing kernel in the
default suite and in CI. Other BLAS libraries ignore the selection, and an
OpenBLAS without this kernel silently uses its default one; the test does not
detect that. With `OPENBLAS_VERBOSE=2` the library used here reports the
Nehalem kernel.

| Mutation (Haswell, Nehalem and Prescott) | Rejection |
| --- | --- |
| Zero shift | Dense residual above the limit |
| Return the eigensolver value instead of the quotient | Rayleigh quotient |
| Do not restore the first omitted energy | Restored omitted bound |
| Do not sort again | Ordered ring energies |
| Move the vectors and energies but not the residuals when sorting again (added after the review) | Ring residual order |
| Cluster scale from shifted energies | Unshifted cluster scale |
| Symmetry scale from the shifted diagonal | Symmetry defect at half the allowance |

**Runs.** `ctest -j2`, nice 19, one BLAS thread, on a host loaded by other
work (sampled one-minute loads 7.7 to 16.0). Older regressions were not run.

| Configuration | `-R ci` without regressions and samples | M7 regressions | M7 samples |
| --- | --- | --- | --- |
| GCC Release, all types | 40/40, 805.21 s | 36/36, 71.19 s | 7/7 |
| GCC Debug with sanitizers, two types | 33/33, 1349.35 s | 33/34, 441.33 s | 7/7 |

The one Debug failure was the 300 s wall timeout of
`regression:ci-fci-water-off:binary64`. Repeated alone it passed in 111.21 s.
The executable used 80.1 s of processor time there and 81.1 s with the former
solver, so the load and not the change caused it. The timeout is unchanged.

The final tree then ran in all four configurations (2026-12-23, `ctest -j2`,
nice 19, one-minute load 8 to 12): the complete suites without regressions,
the M7 regressions, and `ci-solver` on the seven kernels above. There was no
failure, timeout or rerun. Regressions of earlier milestones were not repeated;
the dense path of `ci` is the only library code changed.

| Configuration | Suite without regressions | M7 regressions | `ci-solver`, seven kernels |
| --- | --- | --- | --- |
| GCC Debug with sanitizers, two types | 242/242, 5041.28 s | 34/34, 124.84 s | 7/7 |
| Clang Release, two types | 242/242, 531.48 s | 34/34, 6.69 s | 7/7 |
| GCC Debug with sanitizers, all types | 319/319, 5755.50 s | 36/36, 194.71 s | 7/7 |
| GCC Release, all types | 319/319, 457.45 s | 36/36, 8.18 s | 7/7 |

After these runs only this record was edited.
The pushed commit `fe98ff6` passed
[CI run 51127485686](https://github.com/nakatamaho/mahoqc/actions/runs/51127485686)
in every job, including the four that had failed; the `long` job does not run
on a push.

**Archives.** None was regenerated: every case passes against the existing
references. A comparison of all result fields of the 31 successful pairs
found identical application, iteration and determinant counts and labels.
Energies moved by at most 5.0e-6 (binary32), 3.7e-13 (binary64), 1.1e-31
(binary128) and 6.6e-75 (MPFR-256) hartree. `solver[].shift` is now the actual
shift where dense archives hold zero; the harness does not compare it. The
other changes are roundoff in the residual, relative energy, spin, angular
value and cluster width, and `leading` entries, which are not unique for
degenerate vectors or equal magnitudes.

<a id="metric-step"></a>
## Metric step: plan (2026-12-26)

For the [change](../design/ci.md#metric-step), written before the code ([results](#metric-results)).

- [Weak orbital](scf.md#metric-fixtures), and a spectrum that does not fit the cutoff.
- Levels: with a hand-made level and a planted fault between the present limit $a_{2K_{\mathrm r}}$ and
  $\tau_X$ the run is refused. This shows that the levels did not get the wider limit.
- An ordinary loop for $SC$ in the levels is refused for a weak orbital.
- Four H atoms with a dropped mode, full CI, symmetry on and off: the sorted roots agree within the [budget](scf.md#metric-budgets), clusters as defined there.
  Labels are not compared, since the run without symmetry has $C_1$. They are known by hand: only $s$ functions on a line, so every orbital and every root is totally symmetric, $\Sigma^+$.
- All stored inputs, previous against new program: discrete results equal, labels of each cluster equal as a multiset, energies and densities within the tolerance of the case.

<a id="metric-results"></a>
## Metric step: results (2026-12-26)

- [`test_orbitals.cpp`](../../modules/ci/tests/test_orbitals.cpp), `weak_orbital`: two $s$ functions of a homonuclear pair with the overlap of the weak orbital. The metric test and the levels accept the fixture; a written loop would miss both limits.
  Two orbitals turned into each other keep the metric; with $112e$ of the other species in each level they are accepted, with $144e$ and $1024e$ refused, although $\tau_X=2365e$: the levels did not get the wider limit. A spectrum that does not fit the cutoff is refused.
- *Four H atoms with a dropped mode, full CI:* binary64, binary128 and MPFR(256), symmetry on and off; the sorted roots agree to 1.9e-12, 7.6e-31 and below 1e-66 hartree, at most 0.008 of the [budget](scf.md#metric-budgets). At full rank they run in MPFR(256).
- *CIS of acetylene and a CASCI of butadiyne,* 6-31G, binary64, symmetry on and off: within the budgets. For acetylene only the three lowest roots of the run without symmetry can be compared.
- *Levels in real runs:* at most 0.37 of their unchanged limit. The metric: at most 0.11 of $\tau_X$.
- *Stored inputs:* labels, spins, counts and groups are identical; printed leading determinants of equal weight can change places.

The rest is in the [record of the step](scf.md#metric-results).
The regression case `ci-fci-h4-drop` compares the lowest root only; three [excited roots](scf.md#metric-higher-roots) miss the budget between binary64 and binary128.
