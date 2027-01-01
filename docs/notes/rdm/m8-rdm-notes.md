# M8 working notes: reduced density matrices

Non-normative; accepted by the owner on 2026-12-23.
Documentation only. Follow the
[derivation](../../derivations/rdm/rdm.md), [formulation](../../formulation/rdm/rdm.md),
[design](../../design/rdm.md) and [verification plan](../../verification/rdm.md).

<a id="scope"></a>
## Scope

Owner decisions of 2026-12-23 (binding):

1. **Size.** No orbital limit, only the memory limit. Packed spin blocks.
   Order 2 by default, orders 3 and 4 on request.
2. **States.** Every returned root, ground or excited. Transition matrices of
   order 1 only. Averages over degenerate roots are deferred.
3. **Spin.** Store spin blocks; also report the spin-summed matrices of
   orders 1 and 2.
4. **N-representability.** Report P, Q and G in the output. T1 and T2 are an
   option of the executable, off by default. The tests check all of them.
5. **Interface.** New module `rdm`; an optional object `ci.density` in
   `mahoqc-ci`; no new executable. Without the object, output and cost of M7
   are unchanged.

The [roadmap](../../../ROADMAP.md) fixes the content: orders 1 to 4 from CI wave
functions with checks of contraction, symmetry, N-representability and the
recomputed energy. Variational 2-RDM optimization is outside it. M10 (MP2) and
M11 (CCSD and CCSD(T)) produce density matrices of their own and fill the same
container, so `rdm` must not depend on `ci`.

<a id="sources-consulted"></a>
## Sources consulted

Read by the AI implementer on 2026-12-23 from local copies. Equations were
read on page images because the text extraction loses them. Page numbers are
the printed ones; external equation numbers belong to the sources. A separate
[second reading](#second-reading) followed on 2026-12-24.

- [MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest), same
  printing as earlier milestones. Section 1.7, pp. 19–23, (1.7.4)–(1.7.6):
  expectation values, one- and two-electron density matrices in spin orbitals.
  The book puts a bar on these spin-orbital matrices; here a bar means a sum over spin.
  Section 2.7, pp. 61–63, (2.7.8)–(2.7.13): spin-summed orbital densities, the
  symmetries that remain and the antisymmetry that is lost.
- [Löwdin (1955)](../../references/bibliography.md#lowdin-1955), p. 1513, (36),
  (41): for a single determinant all higher density matrices are determinants
  of the first-order one; this concerns the single determinant, not its projected sum. This is paper III of the series.
  Note 1 on p. 1509 identifies papers I and II; (36) and the energy relation (41) point to paper II. Neither
  was opened, so nothing about natural orbitals is attributed to Löwdin here.
- [Coleman (1963)](../../references/bibliography.md#coleman-1963), p. 670: three
  normalizations in use, and the terms natural state and natural orbital.
  Page 685, theorem 9.3: eigenvalue bounds are sufficient for the one-particle
  matrix for ensemble representability at the stated normalization; not a
  pure-state sufficiency criterion; (9.8): single determinant.
- [Garrod and Percus (1964)](../../references/bibliography.md#garrod-percus-1964),
  pp. 1765–1766, (5.1)–(5.8), (5.11), (5.15): conditions for fermions, the $G$ and
  $Q$ operators. They state that sufficiency has not been shown for the subsidiary conditions of their section 5.
- [Erdahl (1978)](../../references/bibliography.md#erdahl-1978), pp. 715–717: real spaces of
  cubic plus linear operators. The square has degree at most four in two restricted classes, with one
  symmetry type of the cubic part in each square; mixing the types can give degree six. A diagonal three-index example. No explicit
  matrix, name or border of $T1$, $T2$ or $T2'$.
- [Nakata et al. (2001)](../../references/bibliography.md#nakata-2001), p. 8283,
  (2.2)–(2.6), (2.13)–(2.16).
- [Zhao et al. (2004)](../../references/bibliography.md#zhao-2004), pp. 2096–2098,
  (1)–(3) in section II A, (8)–(13) in II B, (14)–(27): definitions, $P$, $Q$, $G$, $T1$, $T2$, and the spin condition (21).
- [Nakata et al. (2008)](../../references/bibliography.md#nakata-2008), pp. 164113-2
  to 164113-4 (the displays of density matrices and conditions cited here are unnumbered): $P$, $Q$, $G$, $T1$, $T2$, $T2'$.
  Section II B credits $T2'$ to Braams et al. and says that Mazziotti derived the
  same condition; neither reference (28, a book contribution, and 29, several works) was consulted.

<a id="second-reading"></a>
### AI second reading, 2026-12-24

A separate AI reader (Pi, GPT-6.3 Astra; not a human) compared rendered page images of the cited MEST sections and of all seven
papers with the M8 documents, including the pages that the judge of 2026-12-23 had read. Compared were normalization, signs, operator order,
assumptions and historical attribution. DOI strings, editions, code and the numerical results of the papers were not checked. The reading
led to the qualifications in these notes; no MahoQC equation changed.

<a id="convention-conversion"></a>
## Convention conversion

MahoQC: $\Gamma^{PQ}_{RS}=\langle a_P^{\dagger}a_Q^{\dagger}a_Sa_R\rangle$
([`NOT-EQ-010`](../../formulation/notation.md#not-eq-010)).

| Source | Its two-particle matrix | In MahoQC symbols |
| --- | --- | --- |
| MEST (1.7.6), bar of the book omitted | $d_{PQRS}=\langle a_P^{\dagger}a_R^{\dagger}a_Sa_Q\rangle$, creators in positions 1 and 3 | $d_{PQRS}=\Gamma^{PR}_{QS}$ |
| Coleman p. 670, (2.1) | Trace one, kernel in coordinates; the primed arguments are conjugated | For $N\ge2$ times $N(N-1)$, the primed pair as the upper (creator) tuple, the unprimed pair as the lower one |
| Garrod and Percus (5.2), (5.3) | Trace $N(N-1)$ | Same normalization |
| Nakata et al. (2001) (2.2), (2008) | $\tfrac12\langle a_{i_1}^{\dagger}a_{i_2}^{\dagger}a_{j_2}a_{j_1}\rangle$ | $\tfrac12\Gamma^{i_1i_2}_{j_1j_2}$ |
| Zhao et al. (2) | $\Gamma(i,j;i',j')=\langle a_{i'}^{\dagger}a_{j'}^{\dagger}a_ja_i\rangle$, creators second | $\Gamma^{i'j'}_{ij}$ |

<a id="operator-comparisons"></a>
### Operator and normalization comparisons

These comparisons explain our conventions and concern only the displayed
expressions, not the papers' numerical results. MahoQC uses its own derivation
throughout. Single places are classified in the [list of misprints](../../references/misprints.md).

- **Partial trace and $Q$.** With the half-normalized pair density of Nakata et
  al. (2001), (2.2) gives a partial-trace factor $(N-1)/2$ rather than its
  reciprocal in (2.5); (2.13) gives a positive rather than negative pair term in
  (2.15). Nakata et al. (2008), p. 164113-3, prints both in these
  forms. The $P$ of 2001 is the half-normalized density, that of 2008 twice as much. In both papers the two operator strings of
  $Q$ reverse both pairs relative to [`RDM-EQ-017`](../../formulation/rdm/rdm.md#rdm-eq-017), which has no net effect. The operators
  need plus twice the half-normalized density with its two pairs exchanged; the printed expansions do not exchange them. With the sign
  corrected this is the transpose of $Q$ for complex entries, and the same matrix for the real ones assumed in 2001.
- **$Q$ of Garrod and Percus.** In (5.8) and (5.15) the negative delta term of the second labels has $\gamma$ with $n_1$ as first and $m_1$ as second argument;
  [`RDM-EQ-017`](../../formulation/rdm/rdm.md#rdm-eq-017) requires the reverse. Real symmetric matrices are not affected.
- **$G$.** The centered $G$ of Garrod and Percus is not the linear $G$ of
  [`RDM-EQ-018`](../../formulation/rdm/rdm.md#rdm-eq-018); only the conditions are equivalent, at fixed particle number (Zhao et al.,
  p. 2097, after (13)). Nakata et al. (2001), after (2.16), also call a nonlinear form equivalent, but their ref. 16 is Erdahl and Garrod.
- **$T1$ of 2008.** On p. 164113-4 the second operator product exchanges the two triples relative to the reversed product that is
  needed; the expansion has the triple $i$ as row.
- **$T2$ of 2008.** On p. 164113-4 we match the $T2$ expansion by pairing adjoint products
  as in [`RDM-EQ-020`](../../formulation/rdm/rdm.md#rdm-eq-020), rather than using the
  first product as printed, which singles out another slot. Separately from this, the expansion agrees with our equation when the triple $j$ is the **row** and $i$ the
  column; with $i$ as row it is the transpose.
- **$T2'$.** We couple two operators that each remove one electron
  ([`RDM-EQ-116`](../../derivations/rdm/rdm.md#rdm-eq-116)); the displayed $A$ and $B$
  change the particle number in opposite directions. Our border uses twice the
  half-normalized pair density, up to a pair-order sign, rather than the single
  factor printed there.
- **Complex entries.** We retain the operator index order in $Q$ and $T1$. The
  real density matrices of the 2001 paper and the real parameters in section II B
  of the 2008 paper should be distinguished from the general complex case. In Zhao
  et al. (2004), (15) gives the transpose of (14), immaterial for real matrices.

<a id="decisions"></a>
## Decisions on the open points

Accepted with the documents; reasons are in the [design](../../design/rdm.md).

| Point | Decision |
| --- | --- |
| Construction | Inner products of annihilation vectors ([`RDM-EQ-004`](../../formulation/rdm/rdm.md#rdm-eq-004)), not recursion over excitation operators. No replacement tables beyond ranks, no intermediate leaves the complete $(N-k)$-electron space, and truncated spaces need no special case |
| Replacement tables | The M7 [note](../../design/ci.md) expected threefold and fourfold same-spin tables for truncated spaces. This form does not need them |
| Batches | Fixed row and column tile sizes. The memory limit accepts or refuses and never changes a number |
| Labels | Used to skip zero elements; the packed layout keeps them as exact zeros, so its index formula does not depend on the point group |
| Layer | `rdm` in layer 2 on `core` and `linalg` only; labels enter as integer codes |
| $T2$ and $T2'$ | The option reports both. $T2$ is a leading submatrix of $T2'$ and costs no second assembly |
| $\langle\hat H^2\rangle$ and angular momentum | Tests only. As a check of $E^2$ it is valid for full spaces only |
| P condition | Reported, but the matrix is a Gram matrix by construction: weak evidence |
| Failed check | `numerical_failure`; see [decision 1](#open-questions) |
| Undecidable check | Where rounding hides a real fault, report the value as `not_decisive`; neither passed nor failed ([rule](../../design/rdm.md#thresholds)) |
| Contraction | Undivided partial traces with their factors, because a factor can be zero |
| Files | Published only after all checks of all roots and pairs ([publication](../../design/rdm.md#publication)) |
| Natural orbitals | Of the spin-summed matrix, per label; occupations inline |

<a id="open-questions"></a>
## Decisions on the open questions

Owner decisions of 2026-12-23 (binding):

1. **A failed decisive check.** `numerical_failure`, null results and exit status 1
   before any file is published, with a message naming root or pair, order or
   block, value and limit. A `not_decisive` check is a limit of the report: it
   gives a warning and does not stop the run.
2. **Primary source of $T2'$.** The independent derivation is accepted, with Nakata
   et al. (2008) for comparison and secondary attribution only. The primary papers
   are read and compared if copies are supplied.
3. **Reach of the PySCF comparison.** Orders 1 and 2 are required, with documented
   conventions; higher orders and transitions only where the published user
   interface determines normalization, index order and bra and ket. If a required
   comparison is undocumented, the gap is reported to the owner. The independent
   verifier is mandatory at every order in either case.
4. **Comparison with printed formulas.** It stays in
   [one place](#operator-comparisons) of these notes.

<a id="scratch-checks"></a>
## Scratch checks

Exact arithmetic on complex Gaussian integers with fixed seeds, outside the
repository; drafting evidence only, not verification evidence.

- Definition, string phase, traces, contractions, Hermiticity, spin and label
  selection for orders 1 to 4, for one state and for transitions: full spaces,
  CIS sectors, CISD, an arbitrary set of seven determinants, one electron and
  a fully polarized case.
- $Q$, $G$, $T1$, $T2$ and the border of $T2'$ against their operator definitions;
  exact inertia of every condition matrix for three orbitals; twelve single
  sign changes in the 2-RDM, all detected by the conditions.
- Energy, both forms of the spin, the spin-summed contraction, the square of
  one-body operators and $\langle\hat H^2\rangle$ on full, CISD and CIS spaces;
  equality with the projected norm on the full space only.
- Spin exchange at zero projection, equality of spin-summed matrices over a
  multiplet, zero spin-summed transition between singlet and triplet,
  one-determinant and inactive-orbital formulas, packed positions for
  $k\le4$ and six orbitals.
- Operator identities of the [derivation](../../derivations/rdm/rdm.md) on the
  complete Fock space of three orbitals.

Repeated or added after the judgement: complex natural orbitals; undivided partial
traces including zero factors and exhausted spins, for one state and transitions;
the full $T2'$ quadratic form with nonzero border terms; the split of
$\lVert\hat H'\Psi\rVert^2$ on full, leaking and leak-free truncated spaces; the local
operator identities for all index patterns on all 64 states of six modes; packed
addresses for up to six orbitals.
