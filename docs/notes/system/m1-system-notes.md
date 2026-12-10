# Working notes: the molecular system (M1)

Status: non-normative working notes for milestone M1
([`ROADMAP.md`](../../../ROADMAP.md)). They record how the scope was read,
which sources were consulted, the questions that arose, and how each was
settled. The normative statements are in
[`molecular-system.md`](../../formulation/system/molecular-system.md).

## Scope

M1 defines a molecule as a set of point nuclei with an integer total charge and
a spin multiplicity, and computes from it the nuclear repulsion energy and the
numbers of electrons of each spin. No electronic structure is computed. The
input side exists from M0: [`input-output-schema.md`](../../design/input-output-schema.md)
("System" and "Geometry") and the `io` module, which parse the geometry, the
charge, and the multiplicity, and convert coordinates to bohr.

The owner's decisions of 2026-12-08 fix the scope:

1. Element symbols for $Z = 1, \ldots, 118$ are accepted; which elements a
   method supports is decided by later modules.
2. Nuclei are point charges with charge $Z_A$. Finite nuclear models are
   deferred to M19.
3. No ghost atoms, no external point charges, no nuclear-charge overrides.
4. $N = \sum_A Z_A - \mathcal Q$; an error if $N < 0$, if $\mathcal M - 1 > N$,
   or if $N$ and $\mathcal M - 1$ differ in parity. $N = 0$ is accepted.
   $N_{\alpha} = (N + \mathcal M - 1)/2$ and $N_{\beta} = (N - \mathcal M + 1)/2$,
   with $N_{\alpha} \ge N_{\beta}$.
5. Two nuclei at exactly zero distance are an error; no warning for short
   distances.
6. Output: nuclear repulsion energy, electron count, alpha and beta counts. No
   gradient.
7. The nuclear repulsion sum runs in a fixed atom order. Whether binary32 is
   adequate is established in verification against `mpfr`.
8. Executable `mahoqc-system`.

## Sources consulted

| Source | What was read | Use |
| --- | --- | --- |
| [IUPAC periodic table, 4 May 2022](../../references/bibliography.md#iupac-periodic-table-2022) | The whole one-page table, as text extracted with `pdftotext -layout` | Element symbols and atomic numbers |
| [CODATA 2022](../../references/bibliography.md#codata-2022) | Table XXXIII, the entries for the vacuum electric permittivity, the fine-structure constant, and the Hartree energy; Table XXXV, the section "Atomic units (a.u.)" | The expression of the Hartree energy as $e^2/(4\pi\epsilon_0 a_0)$, and the atomic units of charge, length, and energy |
| [Loos (2026)](../../references/bibliography.md#loos-2026) | Section 1.1.1 (Eqs. (1.1)–(1.6)), Eqs. (1.66)–(1.67), Section 1.6.1 (Eqs. (1.237)–(1.241)), and the text around Eq. (1.245) | The molecular Hamiltonian with the nucleus-nucleus repulsion in atomic units; spin quantum numbers of a collinear determinant |

Equation numbers in parentheses, such as (1.3b), are those of the cited source.
They are a different namespace from MahoQC equation IDs.

The SI form of the Coulomb interaction of two point charges,
$q_1 q_2 / (4 \pi \epsilon_0 r)$, is used as the physical starting point. None
of the sources above states it as a law; it is standard electrostatics, and the
derivation states it as an assumption. Its normalization is consistent with the
two CODATA expressions $\alpha = e^2/(4\pi\epsilon_0 \hbar c)$ and
$E_{\mathrm h} = e^2/(4\pi\epsilon_0 a_0)$, which use the same factor
$4\pi\epsilon_0$, and its result in atomic units agrees with Eq. (1.3b) of Loos
(2026). No textbook of electrostatics was opened for this work, and none is
cited.

<a id="reading-of-the-iupac-table"></a>
### Reading of the IUPAC table

The table prints, for each element, the atomic number, the symbol, the name,
and the standard atomic weight. Only the symbol and the atomic number are used.
The text extraction places the lanthanoids and actinoids in separate rows below
the main table, and places the numbers of a row on the line above its symbols.
The symbols were paired with their atomic numbers by column position, and the
118 pairs obtained were compared with a list written independently from
general knowledge; the two agreed for every element. The pairing script was a
temporary aid and is not part of the repository. The list in
[`molecular-system.md`](../../formulation/system/molecular-system.md#geo-def-001)
was generated from the checked list, so that no symbol was typed twice.

In review, a second extraction was made with a different script that paired
the number lines with the symbol lines by token order; its 118 pairs agreed
with the formulation table without exception. By owner decision of 2026-12-08
these two machine extractions are the evidence for the table.

Every symbol has one or two letters, an upper-case first letter, and a
lower-case second letter. This agrees with the form the `io` module already
checks (`is_element_symbol`), so the symbol grammar of M0 needs no change.

## Questions settled while writing

- **Which symbol for the multiplicity, the charge, and the spin.** Loos (2026)
  writes $M$ for the number of nuclei and $M_A$ for nuclear masses, and MahoQC
  uses $Q$ and $S$ as combined spin-orbital indices. The multiplicity is
  written $\mathcal M$ and the charge $\mathcal Q$. The first draft kept $S$
  for the total spin in spin contexts; review found that this overloads $S$
  against the distinct-symbol policy of `notation.md`, and the owner decided on
  2026-12-08 that the total spin is $\mathcal S$, its projection
  $\mathcal M_S$, and the operators $\hat{\mathcal S}^2$ and
  $\hat{\mathcal S}_z$. Recorded in
  [`notation.md`](../../formulation/notation.md#molecular-system), with the
  departures from Loos (2026), including $M \to N_{\mathrm{nuc}}$, in its
  relation table.
- **Which $\mathcal M_S$ the counts describe.** A multiplet of total spin
  $\mathcal S$ has the components $\mathcal M_S = -\mathcal S, \ldots, \mathcal S$
  (Loos (2026), Eq. (1.240)). The owner's formulas correspond to
  $\mathcal M_S = \mathcal S$, the component with the most $\alpha$
  electrons. The derivation shows that this choice gives $N_{\alpha} \ge N_{\beta}$
  and that the admissibility conditions are the same for every component.
- **Whether the counts describe a pure spin state.** They do not need to. The
  counts fix $\mathcal M_S$ only; whether a method produces an eigenfunction of
  $\hat{\mathcal S}^2$ is a property of that method (Loos (2026), Eq. (1.244) and the text
  that follows it).
- **Where the coincidence test is made.** "Exactly zero distance" is read in
  the working scalar type, after the coordinates are converted to bohr. Two
  coordinates whose decimal texts differ can round to the same value in
  binary32 and not in binary64; the outcome then depends on the scalar type.
  This is stated in the design and tested.
- **Error of the computed distance.** Two nuclei with distinct converted
  positions can still yield a computed distance of zero or an infinite one,
  when the squares underflow or overflow. The first draft reported this as
  `numerical_failure` without a location. Review pointed out that it is a
  deterministic property of the input together with the scalar type, like a
  coincidence in the working type and like the error of `io` for a coordinate
  outside the range of the type; by the judge's decision of 2026-12-08 it is
  `invalid_input` located at the offending atom
  ([`system.md`](../../design/system.md#validation-and-errors)).
- **Whether the admissibility conditions are sufficient.** The first draft
  showed only that a collinear determinant with $\mathcal M_S = \mathcal S$
  exists when the conditions hold, which does not make it a state of total
  spin $\mathcal S$. The derivation now proves that the determinant with
  $N_{\beta}$ doubly occupied and $2\mathcal S$ singly occupied $\alpha$
  orbitals is an eigenfunction of $\hat{\mathcal S}^2$, from Loos (2026),
  Eq. (1.245), and the range of $\mathcal M_S$
  ([`electron-counts.md`](../../derivations/system/electron-counts.md#sufficiency)).
- **`method` and `basis` in the input of `mahoqc-system`.** The first draft
  rejected them. That contradicted
  [`input-output-schema.md`](../../design/input-output-schema.md), which says
  that both are accepted, not checked, and echoed; by the judge's decision of
  2026-12-08 `mahoqc-system` follows the schema.

<a id="open-questions"></a>
## Open questions

1. **Binary32 adequacy criterion.** Owner decision 7 says that the adequacy of
   binary32 is established against `mpfr`. The verification plan
   ([`system.md`](../../verification/system.md#binary32-adequacy)) measures the
   error and checks it against the a priori bound, but MahoQC has no stated
   accuracy requirement for a nuclear repulsion energy in binary32. The
   criterion for "adequate" therefore remains to be set by the owner once the
   data exists, in the same way as ROADMAP.md treats agreement for PM6 and xTB.
   **Decided by the owner on 2026-12-08 for the nuclear repulsion energy:**
   binary32 is accepted while the a priori bound $\gamma_{m+6}$ is at most
   $10^{-4}$, that is, for at most 58 nuclei, chosen over a size read from the
   measurements; binary64 and wider types are not restricted
   ([`system.md`](../../design/system.md#size-limit-of-binary32)).

## Questions decided by the owner (2026-12-08)

2. **Regression comparison of integer results.** The harness compared only
   quantities, objects with a unit, so a change of an electron count would not
   have failed a regression case. Decided: integer results are compared
   exactly, with no tolerance
   ([`regression-harness.md`](../../design/regression-harness.md#integer-results));
   the tools change in the implementation stage
   ([`system.md`](../../verification/system.md#integer-comparison-in-the-harness)).
3. **Prefix `GEO` for electron counts.** Decided: the description of `GEO`
   becomes "Molecular system: geometry, nuclear repulsion, electron counts" in
   [`equation-id-prefixes.md`](../../provenance/equation-id-prefixes.md) and in
   [`AGENTS.md`](../../../AGENTS.md). This widens the description and assigns
   no new meaning; no ID changes.
4. **Second reading of the IUPAC table.** Decided: the two independent machine
   extractions, by the writer and by the reviewer, are the evidence; no reading
   by a person is required
   ([`system.md`](../../verification/system.md#source-fidelity)).
