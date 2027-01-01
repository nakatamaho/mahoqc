# M6 working notes: conventional MP2

Non-normative, 2026-12-17. Documentation only. Follow the
[derivation](../../derivations/mp2/mp2.md), [formulation](../../formulation/mp2/mp2.md),
[design](../../design/mp2.md) and [verification plan](../../verification/mp2.md).

<a id="scope"></a>
## Scope

Owner decisions, 2026-12-17: closed-shell RHF and collinear UHF, all
electrons by default, explicit frozen core, separate unscaled same-spin
and opposite-spin energies. Block both transformation and summation in
the working M4 group, including multidimensional species. Neither labels
on a dense sum nor mandatory reduction to one-dimensional species suffices.
ROHF does not select a unique perturbation partition; defer ROHF-MP2
(decided later, for M10: [notes](m10-mp2-gradients-notes.md#scope)).
No SCS or SOS variants. The [roadmap](../../../ROADMAP.md) leaves gradients,
densities and natural orbitals to M10. No fitting, Laplace transform,
local domains or alternatives to canonical orbitals.

## Original drafting record

- [Helgaker, Jørgensen and Olsen (MEST)](../../references/bibliography.md#helgaker-jorgensen-olsen-mest).
  Checked the index under MP2 energy and one-index transformations.
  Chapter 14, pp. 726–728, (14.1.8), (14.1.10)–(14.1.11), (14.1.20)–(14.1.23):
  normalization and projected perturbation equations. Pages 740–742,
  (14.2.3)–(14.2.8), (14.2.12)–(14.2.15), (14.2.19)–(14.2.23): canonical
  Fock spectrum, allowed substitutions and first-order doubles. Pages
  745–747, (14.2.41)–(14.2.44), (14.2.50)–(14.2.54), (14.2.58)–(14.2.59):
  energy accounting, antisymmetrization and noninteracting systems. Checked
  (14.2.53) visually: restricted pair order and an external minus sign
  with a positive excitation energy. Page 766, (14.4.56) and discussion:
  closed-shell cost. Chapter 10, pp. 489–490, §§10.8.7–8, discusses a
  one-index change for orbital variations and the cost of a full MO
  transformation; it is not our sequence of four contractions.
- [Loos (2026)](../../references/bibliography.md#loos-2026), p. 21 (1.103),
  p. 40 (1.233)–(1.236), pp. 60–63 (1.367)–(1.384): bracket permutation,
  singles, electronic partition, unrestricted index counting, real RHF,
  transformation and scaling. Use the [repository conventions](../../formulation/notation.md#mp2-notation):
  fourth AO index distinct from spin, spin-resolved spatial energies,
  denominator indexed by holes then particles, nuclear term in the total.
  Contract both holes first to reduce intermediate sizes. Derive the UHF
  split and the quartet mask from spin orthogonality and M4, not by treating
  a closed-shell formula as one formula per spin.
- Intended primary sources: [Møller and Plesset](../../references/bibliography.md#moller-plesset-1934),
  [Binkley and Pople](../../references/bibliography.md#binkley-pople-1975),
  [Pople, Binkley and Seeger](../../references/bibliography.md#pople-binkley-seeger-1976).
  At first drafting only prior Crossref metadata was available for these
  three papers. The following record supersedes that reading status.

<a id="second-reading"></a>
## Source conversions: AI second reading, 2026-12-17

The reviewer reported checks of the UHF papers and convention differences.
For this revision the AI implementer reopened the following passages and
checked them against the [derivation](../../derivations/mp2/mp2.md) and
[notation](../../formulation/notation.md#mp2-notation), not against another
implementation. This was not a repeat of the earlier Crossref checks.
At this reading the 1934 paper was still known only through metadata;
see the [later check](#mp1934-reading).

- Binkley and Pople, p. 230 (1)–(4): the UHF Fock partition gives HF
  through first order. Each ascending hole and particle pair occurs once;
  the external minus with positive excitation gives our signed denominator.
  In (3) spin-space labels $i,a$ share electron one, $j,b$ electron two:
  direct spatial $(ia|jb)$, not $(ij|ab)$. The second-order correction
  estimates, but does not define, the exact energy difference from UHF.
- Pople, Binkley and Seeger, p. 1 confirms Symposium No. 10 (1976).
  Pages 3–4 (2)–(12), (14): canonical UHF, Brillouin cancellation and
  doubles; their excitation denominator is $-\Delta$. The particle bra in
  (10) and hole bra in (14) give conjugate elements by Hermiticity. Ordered
  sums need the quarter; (13) is a norm squared, not an energy. Page 7 §5
  (34) and discussion give separate spin expansions and hole-first
  one-index cost, not our unpacked counts or schedule. Page 8 §6 discusses
  separation and degenerate rotations; we require compatible projectors.
- MEST, ch. 14, pp. 726–728, 740–742 and 745–747 (equation ranges above):
  projection off the reference, positive excitation, descending unique pairs
  (reverse both pairs), nuclear repulsion separate from the electronic
  corrections and included once in HF total, and additivity. Page 764
  (14.4.40) defines the twice-direct minus exchange combination in p. 766
  (14.4.56): fourth-order energy work versus fifth-order transformation.
  Chapter 10, pp. 488–490 (10.8.60)–(10.8.61) and discussion after
  (10.8.65) concern orbital variation, not four successive quarter transforms.
- Loos (1.103), (1.233)–(1.236), (1.367)–(1.384): transition pairs and
  vanishing singles, electronic rather than total energy. The direct and
  exchange terms are not OS and SS; see the [spin reduction](../../derivations/mp2/mp2.md#mp2-eq-108).
  The general contraction order is 4,3,2,1; ours is 1,3,2,4.

Freezing policy, numerical gates, blocking and interfaces are MahoQC choices.

<a id="mp1934-reading"></a>
## Møller and Plesset: AI second reading, 2026-12-19

An independent AI second reader (not a human reviewer) checked rendered
images of [Møller and Plesset (1934)](../../references/bibliography.md#moller-plesset-1934),
pp. 618–622. Numbers in parentheses below belong to the paper.

For (9)–(16), let $C$ denote half the sum of direct minus exchange
over all ordered occupied spin-orbital pairs.
The paper subtracts $C$ from the many-electron Fock sum and adds it to
the residual. Its zeroth-order reference energy is the electronic HF
energy and its first energy correction vanishes (36). In [our unshifted partition](../../derivations/mp2/mp2.md#mp2-eq-104)
the corresponding energies are electronic HF plus $C$ and $-C$. The shift
cancels in energy differences and has no off-diagonal matrix elements.
The paper sets degeneracies aside; (28)–(29) use zeroth-order energies
despite the apparent missing order mark in the prose after (26).

The [spectral sum](../../derivations/mp2/mp2.md#mp2-eq-103) matches (29).
The paper states the singles cancellation and gives the antisymmetrized
double in (39), with the virtual bra rather than our occupied bra. Hermitian
reversal preserves the modulus square. The denominator in (40) is the occupied
energy sum minus the virtual energy sum. Count independent determinants once: the text after (30)
allows independent labels, but (40) prints neither pair restrictions nor
a quarter. Each nonzero double has four ordered representations, hence
[our unique pairs](../../derivations/mp2/mp2.md#mp2-eq-106) or the quarter in
[our ordered sum](../../formulation/mp2/mp2.md#mp2-eq-003).

There is no visible plus between the two right-hand terms in (21), nor
a visible half on the diagonal subtraction in (33) needed to cancel the
term in (34). We rely on independent projection and determinant expectation,
not literal agreement at those steps ([entries](../../references/misprints.md#moller1934)). Spin is included in the coordinates,
but the [RHF and UHF spatial reductions](../../derivations/mp2/mp2.md#mp2-eq-107),
including the same- and opposite-spin weights, are not given in this paper.

## Checks made while drafting

- Enumerated all 16 spin assignments with integer direct and exchange
  values from −3 through 3 (49 pairs). Before dividing by four, equal
  hole spins gave twice the squared difference; unlike spins gave twice
  the sum of squares. For just one occupied and one virtual spatial level
  only one opposite-spin double survives. An exchange term cannot be
  subtracted from an unlike-spin integral in a fixed spin order.
- For the two-dimensional species of C3v the traces on identity, the two
  turns and three mirrors are 2, −1 and 0. Averaging powers one through
  four gives 0, 1, 1, 3. Four such factors thus admit more than one
  invariant; keeping only matching rows is unsafe. In a linear group
  two frequency-one planes contain frequency two even without a delta AO.
- Compared the M3 final diagonalization and [M4 filling rules](../../design/symmetry.md#c-scf-contract).
  Fixed occupations need not be Aufbau. The determinant can change sign
  while both occupied projectors remain invariant. Neither fact alone
  justifies switching off symmetry. A zero or inverted gap needs a separate
  decision. Evaluated the proposed precision factors, not molecular errors.

## Working decision

Use explicit partners in every final M4 group. Combine adapted columns with
MO coefficients first, then share occupied-first prefixes and stream allowed
leaves together with their exchange partners. Savings can be small; reduced
channels would need multiplicity bases, phases and exchange recoupling.
Abelian-only descent or filtering dense output would miss the requirement.

<a id="proposals"></a>
## Owner decisions on the interface and policies

The owner approved these three choices on 2026-12-17; see the
[design](../../design/mp2.md):

1. `mp2.frozen_core`: integer zero (default) through the
   smaller spin population. Lowest occupied columns independently per spin,
   paired for RHF, not necessarily coincident for UHF. Whole copies and
   resolved cuts even off; no element, irrep or virtual lists. Validate
   before returning zero for empty sectors.
2. Fresh real M3/M4 solve (enabled binary32/64/128 and MPFR),
   compatible v3 restart as guess only. Keep final physical orbitals, rank,
   geometry, group and spin projectors. A determinant sign is harmless;
   broken symmetry requires off or a compatible group. Require measured
   convergence and resolved positive within-spin gaps even for fixed roots.
   Refuse ambiguity, inversion or range loss; no shifts, screening,
   averaging, retries or partial results.
3. `mahoqc-mp2`, additive input v2/output v3, HF fields and
   side-cars plus `results.mp2` components, corrected total, selections and
   compact diagnostics including thresholds in the common envelope. No new
   restart or amplitude files. Positive integer `mp2.memory_mib` (default
   512) for additional rank-four payload only; refuse rather than spill.
