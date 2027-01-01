# M7 working notes: configuration interaction

Non-normative, 2026-12-19. Documentation only. Follow the
[derivation](../../derivations/ci/ci.md), [formulation](../../formulation/ci/ci.md),
[design](../../design/ci.md) and [verification plan](../../verification/ci.md).

<a id="scope"></a>
## Scope

Owner decisions of 2026-12-19 (binding):

1. Determinant-based CI: CIS for excited states, CISD, CASCI and full CI.
2. Reference orbitals from RHF and ROHF only. CI on UHF orbitals is out of
   scope.
3. Work in the determinant space of a requested $\mathcal M_S$, compute
   $\langle\hat{\mathcal S}^2\rangle$ for every root and report only roots of
   the requested total spin. No configuration-state-function basis. Define
   root counting and selection honestly where truncated determinant spaces
   are not closed under $\hat{\mathcal S}^2$.
4. Block the determinant space by the largest Abelian subgroup of the M4
   working group (D2h and its subgroups); report full-group labels where
   they can be determined; define how the subgroup and its orientation
   follow from M4.
5. Frozen core as in MP2: one integer count, default all electrons
   correlated, whole levels. In CASCI the inactive occupied orbitals lie
   outside the active space; define the CASCI active-space input.
6. An integral-file (FCIDUMP) writer as a converter outside the modules, for
   external comparison and later verification; no reader in M7. Knowles and
   Handy (1989) defines the format.

Design constraint of 2026-12-17 for later milestones: M8 builds 1- to
4-RDMs from these CI vectors; M9 uses full CI as its independent verifier,
and a later Gausslet coupled-cluster project uses M9 as reference. Keep the
Hamiltonian action separate from the eigensolver, keep integral access
behind an interface, keep a small independent determinant verifier, full
scalar templating, and nothing that blocks complex scalars.

Out of scope here: orbital optimization (CASSCF), size-extensivity
corrections, multireference and selected CI, densities (M8).

<a id="owner-decisions-on-the-review"></a>
### Owner decisions on the review (2026-12-19, binding)

Recorded separately from the six decisions above; they follow the review
findings R1–R18 and the judgement of 2026-12-19.

1. **ROHF truncated spaces.** Class sectors (closed, open, virtual) with
   the rule of review item R1: ROHF CIS is the span of the sectors with
   $L\le1$ minus the reference multiplet, which is the sector $L=1$ for
   $\mathcal S=\mathcal S_{\mathrm{ref}}$ and $L\le1$ otherwise; CISD is
   $L\le2$. The exact content (review item R2) is stated in
   [`CI-EQ-004`](../../formulation/ci/ci.md#ci-eq-004), and output and manual
   say that the ROHF spaces are larger than determinant ROHF-CIS. For RHF
   they equal ordinary CIS and CISD.
2. **Full-group labels.** M7 includes the angular-momentum route, $\Lambda^2$
   for linear molecules and $\mathcal L^2$ for atoms from the one-body
   rotation generators, so that Π, Δ, ... and S, P, D, ... states are
   labelled; other degenerate states keep the unambiguous-restriction rule
   (null otherwise). It has its own derivation, formulation, design and
   verification.
3. **Module and integral file.** New module `ci` and executable `mahoqc-ci`
   confirmed. An FCIDUMP is written only from a CI run; there is no
   integrals-only path.

Items settled by the judge are recorded as "settled in review, 2026-12-19"
in the [decisions table](#decisions-on-the-open-questions) and in the
documents, not as owner decisions. The four equation prefixes `CI`, `DET`,
`SPN`, `DAV` and the [notation section](../../formulation/notation.md#ci-notation)
were settled in review.

<a id="sources-consulted"></a>
## Sources consulted

Read by the AI implementer on 2026-12-19 from local copies; page images were
viewed where the text extraction lost equations. External equation numbers
belong to the sources.

- [MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest),
  same printing as earlier milestones. Index entries checked: Brillouin
  theorem, inactive and active Fock matrices, size-extensivity, Davidson,
  strings and the chapter 11 contents.
  - Chapter 1, pp. 3–5, (1.2.1)–(1.2.3), (1.2.16), (1.2.27)–(1.2.29): phase
    factor of creation and annihilation on occupation-number vectors and
    the anticommutators. Pages 9–14, (1.4.2)–(1.4.7), (1.4.15)–(1.4.25),
    (1.4.37)–(1.4.42): one- and two-electron operators, their matrix
    elements between occupation vectors (the determinant rules) and the
    electronic Hamiltonian. Used for [`DET-EQ-101`](../../derivations/ci/ci.md#det-eq-101)
    and [`DET-EQ-103`](../../derivations/ci/ci.md#det-eq-103).
  - Chapter 2, pp. 38–40, (2.2.28)–(2.2.38): spin operators and the identity
    for the total spin (page image checked). Pages 46–51, (2.4.1)–(2.4.40):
    determinants are projection eigenfunctions; closed-shell and high-spin
    determinants are total-spin eigenfunctions; (2.4.38) in general they are
    not (page image checked). Used for [`SPN-EQ-101`](../../derivations/ci/ci.md#spn-eq-101).
  - Chapter 10, pp. 441–442, (10.2.15)–(10.2.22): Brillouin theorem and the
    generalized spin-summed stationarity for open shells. The high-spin
    specialization here allows the two closed–virtual couplings to cancel
    without either vanishing. Pages 482–484, (10.8.25)–(10.8.29):
    inactive and active Fock matrices. Used for [`CI-EQ-101`](../../derivations/ci/ci.md#ci-eq-101)
    and [`CI-EQ-104`](../../derivations/ci/ci.md#ci-eq-104).
  - Chapter 11, pp. 523–531, (11.1.1)–(11.1.8), (11.2.1)–(11.2.27): CI model,
    full CI counts, CAS and RAS expansions (section 11.1.3), size-extensivity
    and why the Davidson correction is excluded here. Pages 535–537,
    (11.3.1)–(11.3.21): noninteracting minimal-basis hydrogen molecules,
    compared with [`CI-EQ-106`](../../derivations/ci/ci.md#ci-eq-106) and
    [`CI-EQ-107`](../../derivations/ci/ci.md#ci-eq-107). Pages 540–550,
    (11.4.1)–(11.5.26), page 548 image checked: parametrization, Newton,
    quasi-Newton and Davidson steps, subspace collection and diagonal
    model. Pages 550–554, (11.6.1)–(11.7.16), pages 550 and 552 images
    checked: strings, string order with alpha before beta, RAS string
    classes, determinant representation of the Hamiltonian. Pages 554–568,
    (11.8.1)–(11.8.71): direct CI, string graphs and reverse lexical order,
    the effective one-electron integrals (11.8.8), the spin-separated
    contributions (11.8.29)–(11.8.32), RAS blocks (11.8.46)–(11.8.48) and the
    zero-projection relation (11.8.59)–(11.8.65), the last compared with
    [`SPN-EQ-106`](../../derivations/ci/ci.md#spn-eq-106). Pages 573–574:
    symmetry-broken CI. Rechecked on 2026-12-19 for the review: (11.3.13) is
    the CID energy of the noninteracting system, compared with the CISD
    result of [`CI-EQ-107`](../../derivations/ci/ci.md#ci-eq-107) only on the
    reference-connected branch isolated by fragment number and local parity.
  - Chapter 12: the image check on 2026-12-19 covered p. 623. The independent
    2026-12-22 reading locates the inactive Fock matrix (12.5.12) on printed
    p. 622 and the inactive energy (12.5.16) on p. 623, compared with
    [`CI-EQ-101`](../../derivations/ci/ci.md#ci-eq-101).
- [Loos (2026)](../../references/bibliography.md#loos-2026), pp. 36–41,
  (1.204)–(1.236): determinant rules for one- and two-electron operators,
  the excited-determinant remark (1.232) and Brillouin's theorem. Notation
  as in [notation](../../formulation/notation.md#relation-to-the-source-notation).
- [Roothaan (1960)](../../references/bibliography.md#roothaan-1960),
  pp. 179–181, (4)–(5), (16)–(17), (21), page images checked: invariance of a
  closed-shell determinant under occupied rotations, closed and open orbital
  sets of the open-shell theory, and invariance of the operators under
  separate closed and open rotations. Used for the class-rotation argument
  of [`CI-EQ-102`](../../derivations/ci/ci.md#ci-eq-102).
- [Knowles and Handy (1989)](../../references/bibliography.md#knowles-1989),
  pp. 75–83, all pages; images of pp. 79 and 81 checked. Pages 76–78,
  (1)–(16): full CI problem, determinant set with projection equal to the
  spin quantum number, string addressing. Page 79, (23)–(26): averaged
  exchange so that diagonal corrections keep spin, compared with
  [`DAV-EQ-103`](../../derivations/ci/ci.md#dav-eq-103) at maximal projection.
  Pages 80–81: namelist group `FCI` with `NORB`, `NELEC`, `MS2` (twice the
  spin quantum number), `ISYM`, `ORBSYM` and program options. The example
  uses `$` delimiters; syntax is implementation dependent. It replaces
  one-body integrals with a core Fock operator. The scalar is documented
  separately, not its decomposition or inclusion of nuclear repulsion;
  see [`CI-EQ-101`](../../derivations/ci/ci.md#ci-eq-101) and
  [`CI-EQ-002`](../../formulation/ci/ci.md#ci-eq-002) for MahoQC's choices.
  Only the record semantics of pp. 80–81 were taken. The program structure
  and the read loop printed on pp. 79–81 were not used; the converter and
  the Hamiltonian action are written from [`CI-EQ-007`](../../formulation/ci/ci.md#ci-eq-007)
  and the MahoQC derivation.

<a id="interface-reading"></a>
**Independent page-image reading, 2026-12-22.** Pi (OpenAI GPT-6.3 Astra),
an AI second reader, checked MEST and Knowles and Handy (1989). The owner's
[authorization](../../../SOURCE_INDEPENDENCE.md#interface-specifications-maintained-as-source)
covered only printed interface facts on pp. 80–81 §3.3 of the latter. The
description on p. 81 includes a printed program listing, which this reader read
under that authorization for format facts only; no code was copied or
translated. The MahoQC writer (`a1a1459`) predates this reading. The follow-up
resolved the initial reservation about record layout: **ACCEPT**, no
format discrepancy. After the `FCI` namelist each value precedes integers
$I,J,K,L$. Nonzero $K$ (third integer) denotes a two-electron integral
with chemists' pairs $IJ$ and $KL$. Otherwise $I$ (first integer)
distinguishes one-body records (two orbital numbers then two zeros) from
core energy (four zeros; `CORE` is also available in the namelist). EOF
ends the data, not the scalar. Permutation duplicates and zeros may be
omitted. [`CI-EQ-007`](../../formulation/ci/ci.md#ci-eq-007) and the
[writer](../../../apps/fcidump/main.cpp) agree. The representatives,
traversal, scalar last and omission only by symmetry among unique values
(retaining allowed zeros) are local choices. So is `MS2` equal to
$2\mathcal M_S$ rather than $2\mathcal S$ away from maximal projection.
This was a static interface check, not an implementation reference or a
[PySCF interoperability test](../../verification/ci.md#external-ci).

Comparison remarks. MEST orders determinants with alpha before beta and
uses chemists' integrals in (11.7.2), as MahoQC does; the MahoQC derivation
was written from the anticommutators, not copied. MEST uses $i$ for inactive
and $v,w,x,y$ for active orbitals; MahoQC writes $p,q,r,s$ for active and
$i$ for inactive orbitals and avoids $S$ for spin.

<a id="intended-sources"></a>
<a id="second-reading"></a>
## Primary sources: AI second reading on page images, 2026-12-19

The owner supplied the ten papers below on 2026-12-19. An AI second reader
(Pi, Claude Opus 5.5; an AI reader, not a human reviewer and not the
implementer's sign-off) rendered the relevant pages to images and read them
on the same day; the text layer of the older scans was used only to find
pages. Page and equation numbers belong to the papers. The comparisons are
written into the [derivation](../../derivations/ci/ci.md) at the steps they
concern; the derivations stay independent and no text, table or pseudocode
was taken over. The verdicts and caveats are summarized in the
[verification record](../../verification/ci.md#second-reading).

| Source | Pages read | MahoQC target | Result |
| --- | --- | --- | --- |
| [Davidson (1975)](../../references/bibliography.md#davidson-1975) | 87–93 as images, 94 (references) from the text layer | [`DAV-EQ-101`](../../derivations/ci/ci.md#dav-eq-101), [`DAV-EQ-102`](../../derivations/ci/ci.md#dav-eq-102) | Agrees: correction from the residual and the exact diagonal, same sign (p. 91, step D); convergence by the Weinstein residual bound (step C); restart from Ritz vectors (p. 91). No spin projection, averaged diagonal, guard or shift in the paper. |
| [Knowles and Handy (1984)](../../references/bibliography.md#knowles-handy-1984) | 315–320 as images | [`DET-EQ-104`](../../derivations/ci/ci.md#det-eq-104), [`DET-EQ-105`](../../derivations/ci/ci.md#det-eq-105), [`DAV-EQ-103`](../../derivations/ci/ci.md#dav-eq-103) | Agrees on alpha and beta strings, a determinant set of one projection and a start of the required spin (pp. 316–317). Their averaged diagonal (8)–(10) replaces exchange integrals by the largest one, an approximation, not the exact average of MahoQC. Their lexical string order and intermediate-state scheme (complete spaces only) are not used. |
| [Olsen, Roos, Jørgensen and Jensen (1988)](../../references/bibliography.md#olsen-1988) | 2185–2190 as images, 2191–2192 from the text layer (PDF cover page skipped) | [`DET-EQ-102`](../../derivations/ci/ci.md#det-eq-102), [`DET-EQ-105`](../../derivations/ci/ci.md#det-eq-105), [`SPN-EQ-106`](../../derivations/ci/ci.md#spn-eq-106), [`CI-EQ-103`](../../derivations/ci/ci.md#ci-eq-103) | Agrees: Hamiltonian (6), three-part action (9a)–(9c), zero-projection relation (10)–(13), RAS definition (pp. 2185, 2189). Out-of-space intermediates are avoided there by orbital ordering (27)–(29), in MahoQC by normal ordering. |
| [Roos (1972)](../../references/bibliography.md#roos-1972) | 153–157 as images, 158–159 (results) from the text layer | [`SPN-EQ-105`](../../derivations/ci/ci.md#spn-eq-105), [`CI-EQ-105`](../../derivations/ci/ci.md#ci-eq-105) | Direct CI for closed-shell singles and doubles in spin-adapted functions, solved by a perturbation iteration, not by Davidson's method; singlet projector (4); singles coupling (24) agrees with $A^{(1)}$. Not a determinant or string method. |
| [Roos, Taylor and Siegbahn (1980)](../../references/bibliography.md#roos-taylor-siegbahn-1980) | 157–161, 163 as images | [`CI-EQ-101`](../../derivations/ci/ci.md#ci-eq-101), [`CI-EQ-004`](../../formulation/ci/ci.md#ci-eq-004) | Agrees: complete active space and invariance (pp. 158, 160–161), Hamiltonian (3), integral order (4b), inactive Fock matrix (21a). The inactive energy is not printed there. Printed surname: Siegbahn. |
| [Foresman, Head-Gordon, Pople and Frisch (1992)](../../references/bibliography.md#foresman-1992) | 135–140 as images | [`CI-EQ-104`](../../derivations/ci/ci.md#ci-eq-104), [`CI-EQ-105`](../../derivations/ci/ci.md#ci-eq-105), [size consistency](../../derivations/ci/ci.md#ci-eq-107) | Agrees: closed-shell spin-orbital singles matrix (2.13) and Brillouin (2.14); singlet and triplet combinations stated in words, not printed as matrices. States that CIS is size consistent (p. 138): a draft statement to the contrary was withdrawn. Open shells only as UHF spin contamination (pp. 136, 140); no ROHF CIS. |
| [Maurice and Head-Gordon (1995)](../../references/bibliography.md#maurice-head-gordon-1995) | 361–369 as images | [`CI-EQ-104`](../../derivations/ci/ci.md#ci-eq-104), [`CI-EQ-110`](../../derivations/ci/ci.md#ci-eq-110), [`CI-EQ-004`](../../formulation/ci/ci.md#ci-eq-004) | Agrees on the ROHF Brillouin conditions (p. 364). Their restricted open-shell CIS is a spin-adapted singles space smaller than the MahoQC sector space for every number of open orbitals (see the [comparison](../../derivations/ci/ci.md#ci-eq-110)); it is not a source of the class-sector rule. |
| [Slater (1929)](../../references/bibliography.md#slater-1929) | 1293, 1299, 1305–1307, 1310 as images | [`DET-EQ-103`](../../derivations/ci/ci.md#det-eq-103), [`DET-EQ-106`](../../derivations/ci/ci.md#det-eq-106) | Agrees: diagonal element only; exchange for parallel spins only (p. 1310). No off-diagonal rules. |
| [Condon (1930)](../../references/bibliography.md#condon-1930) | 1121–1122, 1129–1131 as images | [`DET-EQ-103`](../../derivations/ci/ci.md#det-eq-103) | Agrees after reading his pair sum as ordered pairs (factor 2) and his fixed listing order (no explicit phase). |
| [Löwdin (1955)](../../references/bibliography.md#lowdin-1955) | 1509–1510 as images | [`SPN-EQ-105`](../../derivations/ci/ci.md#spn-eq-105) | Agrees: product projector (3), idempotence (5)–(6), spin case (7) over all spins; the stage ordering is MahoQC's. |

Apparent slips inside the sources, not affecting MahoQC: Knowles and Handy
(1984), p. 317, (9) prints a half before the opposite-spin Coulomb sum
(unrestricted sums need a factor one), and the text calls the strings
ascending while printing a decreasing inequality
([entries](../../references/misprints.md#knowles1984)).

<a id="checks-made-while-drafting"></a>
## Checks made while drafting

Floating-point numerical spot checks in scratch scripts outside the
repository (binary64, random real integrals with the eightfold symmetry,
operators built by signed bit actions). They are evidence for drafting
only, not proofs; the symbolic checks of the [plan](../../verification/ci.md#mathematical-checks)
replace them.

- [`SPN-EQ-101`](../../derivations/ci/ci.md#spn-eq-101) against
  $\hat{\mathcal S}_-\hat{\mathcal S}_++\hat{\mathcal S}_z(\hat{\mathcal S}_z+1)$
  for (orbitals, alpha, beta) = (4,2,2), (4,3,1), (5,3,2), (5,4,1): zero
  difference; spectra 0, 2, 6 and 0.75, 3.75, 8.75 as expected.
- [`SPN-EQ-103`](../../derivations/ci/ci.md#spn-eq-103): four orbitals, two
  electrons of each spin: 20 singlets, 15 triplets, 1 quintet, equal to
  the projection-count differences.
- [`SPN-EQ-106`](../../derivations/ci/ci.md#spn-eq-106): every
  nondegenerate full-CI root of a random four-orbital, four-electron
  Hamiltonian satisfied the relation.
- [`DAV-EQ-103`](../../derivations/ci/ci.md#dav-eq-103) against the brute
  average of [`DET-EQ-106`](../../derivations/ci/ci.md#det-eq-106) over all
  spin assignments for four configurations: differences below 1e-15.
- Same-spin normal-ordered line of [`DET-EQ-105`](../../derivations/ci/ci.md#det-eq-105)
  on five orbitals and three electrons: difference 4e-16.
- [`CI-EQ-101`](../../derivations/ci/ci.md#ci-eq-101): five orbitals, one
  inactive, full space with filled inactive orbital against the folded
  active Hamiltonian: spectra equal to 4e-14.
- [`CI-EQ-102`](../../derivations/ci/ci.md#ci-eq-102): a triplet reference
  with one closed, two open and two virtual orbitals. The sector space
  $L\le1$ (19 determinants) kept its spectrum to 8e-15 under random
  rotations within the open and the virtual classes. The alternative
  space defined by the number of doubly occupied open orbitals (15
  determinants) changed its spectrum by 0.51 hartree. The sector space is
  closed under $\hat{\mathcal S}^2$ (zero leakage).
- [`CI-EQ-105`](../../derivations/ci/ci.md#ci-eq-105): two occupied and two
  virtual orbitals; singlet and triplet CIS energies minus the reference
  energy equal the eigenvalues of the two matrices to 3e-15.
- [`CI-EQ-107`](../../derivations/ci/ci.md#ci-eq-107): one, two and three
  noninteracting two-orbital copies, CISD by dense diagonalization against
  the closed form: agreement to all printed digits (12); full CI per copy
  constant.

Checks made while fixing the review (2026-12-19, exact rational arithmetic
with SymPy in a scratch script; drafting evidence only, the
[plan](../../verification/ci.md#angular-momentum-checks) replaces them):

- Real p functions with the rotation generators written from the rotation
  of $x,y,z$: $\sum_kA_k^2=-2I$. With rotation-invariant integrals of the
  isotropic form, $[\hat A_k,\hat H]=[\hat A_k,\hat{\mathcal S}^2]=0$ exactly
  and $\hat A_k+\hat A_k^T=0$; $p^2$ at $\mathcal M_S=0$ (nine determinants):
  three states with $\langle\hat{\mathcal S}^2\rangle=2$ and $\mathcal L(\mathcal L+1)=2$,
  five with $0$ and $6$, one with $0$ and $0$ (³P, ¹D, ¹S); $p^3$ at
  $2\mathcal M_S=1$: one quartet with $\mathcal L(\mathcal L+1)=0$, five doublets
  with $6$, three with $2$.
- A $\pi$ pair with axially invariant integrals: one triplet with
  $\Lambda^2=0$, a degenerate singlet pair with $\Lambda^2=4$, one singlet
  with $\Lambda^2=0$ (³Σ, ¹Δ, ¹Σ); $[\hat A_z,\hat H]=0$.
- Sector $L=0$ spin content ([`CI-EQ-109`](../../derivations/ci/ci.md#ci-eq-109)):
  two open orbitals at $\mathcal M_S=0$ give the $\hat{\mathcal S}^2$ spectrum
  $\{0^3,2^1\}$; three open orbitals at $2\mathcal M_S=1$ give
  $\{(3/4)^8,(15/4)^1\}$.
- The characters $s_is_j$ of $\Gamma(R_k)$ on the eight frame signs give
  B3g, B2g, B1g; the D2 multiplicities of degree $\mathcal L\le5$ are
  $(n_A,n_B)=(1,0),(0,1),(2,1),(1,2),(3,2),(2,3)$.

## Questions settled while drafting

- Spin completeness. A determinant truncation by spin-orbital replacement
  rank is spin complete for a closed-shell reference, because the rank then
  equals the number of virtual electrons, a function of the spatial
  occupation. For a high-spin ROHF reference it is not: in a doublet the
  configuration with one closed hole, one virtual electron and three open
  shells has two rank-one determinants and one rank-two determinant, so
  determinant CIS for ROHF is not closed under $\hat{\mathcal S}^2$ and its
  roots would have nonintegral $\langle\hat{\mathcal S}^2\rangle$. A tolerance on
  $\langle\hat{\mathcal S}^2\rangle$ would then discard physical states rather
  than select them. A sector fixing six spin-resolved counts is invariant
  under class rotations ([`CI-EQ-102`](../../derivations/ci/ci.md#ci-eq-102)),
  but exchanging opposite spins across classes at zero projection can
  change the sector. The level filters in [`CI-EQ-004`](../../formulation/ci/ci.md#ci-eq-004)
  use summed class populations and retain whole configurations at fixed
  projection and label. These unions are spin complete. Class rotations
  preserve the unblocked space; within a block require symmetry-compatible
  rotations. CIS excludes level zero only for reference spin.
  With every space spin complete, selection by spin is exact and the
  tolerance only detects numerical error.
- Spin targeting. With $\mathcal M_S=\mathcal S$ (the default) only
  spins $\ge\mathcal S$ occur, so the lowest roots of spin $\mathcal S$ need
  no deflation of lower spins, and the ordered projector is a product of
  contractions ([`SPN-EQ-105`](../../derivations/ci/ci.md#spn-eq-105)).
- The configuration-averaged diagonal makes the preconditioner commute with
  $\hat{\mathcal S}^2$; Knowles and Handy (1989) agree at $\mathcal M_S=\mathcal S$.
  General fixed projection and omission of the open-pair term for $k<2$
  are local to [`DAV-EQ-103`](../../derivations/ci/ci.md#dav-eq-103).

<a id="proposals"></a>
## Design choices beyond the owner decisions

Proposed by the writer, reviewed and settled in review on 2026-12-19
unless marked as an owner decision; numerical defaults are calibrated in
the named part.

1. Module `ci` at layer 4 depending on `core`, `linalg`, `scf`, `symmetry`
   and `posthf`, executable `mahoqc-ci` (owner decision on the review);
   `posthf::transform_active` as a small public wrapper returning one value
   per unique integral, `posthf::detail::Transform` staying private; generic
   Davidson in `linalg`.
2. Fresh RHF/ROHF reference with the M6 convergence and metric checks; gaps
   only at orbital cuts; $F^{\mathcal I}$ and $E_{\mathcal I}$ from
   `scf::spin_fock`, $\mathcal H$ from `symmetry::aufbau_subgroup`.
3. Truncated spaces by class sectors, $L=\max(h_{\mathrm c},n_{\mathrm v})$,
   with the CIS rule of the owner decision on the review; identical to
   determinant CIS/CISD for RHF; `results.ci.space` reports the levels and
   whether the space equals the determinant truncation.
4. Default $\mathcal M_S=\mathcal S$; key `ci.twice_ms`; roots counted per
   label, components of a multiplet not counted separately; `ci.species`
   default `"all"` for CIS and the reference label otherwise; under `"all"`
   each label returns at most its spin-$\mathcal S$ count.
5. Davidson on the operator shifted by the lowest spin-averaged diagonal
   element, start vectors from ranked determinants projected by
   `project_spin`, spin-averaged diagonal, projection of every correction;
   dense path up to a per-type limit (1024 for binary32 and binary64, 256
   for binary128 and MPFR, calibrated in part C); `ci.solver` override; cap
   100 iterations; `ci.memory_mib` default 1024.
6. Thresholds $\tau_r=8e^{3/4}$, $\tau_E=16e^{4/5}$, $\tau_{\mathcal S^2}=8\sqrt e$,
   $\tau_{\mathrm{ang}}=8\sqrt e\max(1,\omega)$ and the cluster tolerance of the
   design (calibrated in parts C and E); joint spin, angular-momentum and
   energy resolution inside clusters.
7. Colexicographic string ranks, every string group enumerated and ranked,
   groups by class key and label, normal-ordered same-spin action,
   `apply_one_body` between label blocks, output-element ownership as a
   rule for future threading; reproducibility under the runtime-model
   conditions only.
8. Abelian re-adaptation of degenerate levels; local M4 labels with
   characters and exclusive-or codes; full-group labels by the
   angular-momentum route (owner decision on the review) or by unambiguous
   restriction.
9. CASCI input `ci.active_orbitals` and `ci.active_electrons` with the
   active set taken in class and energy order; frozen core rejected for
   CASCI.
10. Output `results.ci` with `space`, `angular_route`, per-root
    `full_group_label` and `angular_momentum`; optional `ci_integrals`
    side-car; no CI-vector side-car in M7; leading determinants; thresholds
    in the common record; error table.
11. `DenseTwoElectron` filled from one value per unique integral, so the
    eightfold symmetry is exact by construction.
12. Converter `mahoqc-fcidump` in `apps/fcidump`, linking `core` and `io`,
    writing `&FCI ... /`, `MS2` as $N^{\mathcal A}_{\alpha}-N^{\mathcal A}_{\beta}$,
    compound-pair record order, round-trip digits, codes $1+b(\Gamma)$;
    only from a CI run (owner decision on the review).
13. Complex scalars not instantiated; templates keep `Scalar` and
    `RealOf<Scalar>` apart and the integral interface carries a symmetry tag.

<a id="decisions-on-the-open-questions"></a>
## Decisions on the open questions

The ten questions the first draft put to the owner, with the decisions of
2026-12-19.

| # | Question | Decision | Decided by |
| --- | --- | --- | --- |
| 1 | ROHF truncated spaces | Class sectors with the CIS rule "$L\le1$ minus the reference multiplet" and the exact content of [`CI-EQ-004`](../../formulation/ci/ci.md#ci-eq-004); CISD $L\le2$ | Owner (decision on the review 1) |
| 2 | Module placement | New module `ci`, executable `mahoqc-ci` | Owner (decision on the review 3) |
| 3 | Transformation reuse | Public wrapper `posthf::transform_active` returning unique values; `posthf::detail::Transform` stays private; M6 path bit-identical | Settled in review, 2026-12-19 |
| 4 | Integral-file header | `&FCI ... /`; accepted if the documented PySCF reader reads the file; `&END` only if it fails, recorded then | Settled in review, 2026-12-19 |
| 5 | Orbital symmetry codes | `ORBSYM`/`ISYM` = 1 + exclusive-or code from the generators of $\mathcal H$; map printed | Settled in review, 2026-12-19 |
| 6 | Vector export | No `ci_vectors` side-car and no `write_vectors` key in M7; M8 uses the library API | Settled in review, 2026-12-19 |
| 7 | Target label default | `"all"` for `cis`, the reference label otherwise; roots counted per label | Settled in review, 2026-12-19 |
| 8 | Full-group labels | Angular-momentum route for C∞v, D∞h and O(3), restriction rule otherwise | Owner (decision on the review 2) |
| 9 | Dense limit, memory default and iteration cap | Per-type dense limit (1024 / 256), 1024 MiB, 100 iterations, calibrated in part C | Settled in review, 2026-12-19 |
| 10 | Thread-count bit reproducibility | No promise beyond the runtime-model conditions; output-element ownership kept as a design rule | Settled in review, 2026-12-19 |

Also settled in review on 2026-12-19: the joint cluster resolution
(review item R3, with the cluster tolerance kept of order $\sqrt e$), the
verifier limits and integral source (R7), the exact eightfold fill (R8),
the named M3/M4 calls (R9), the Davidson shift (R14) and start vectors
(R15), the per-label root count under `"all"` (judge addition J1), the
distinct angular-momentum symbols (J2), the sector set for the block
dimension and refusal count (J3), the source-fidelity corrections (R17)
and the test-time guard (R18).
