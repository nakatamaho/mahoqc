# Working notes: Gaussian basis functions and molecular integrals (M2)

Status: non-normative working notes for milestone M2
([`ROADMAP.md`](../../../ROADMAP.md)). They record how the scope was read,
which sources were consulted and for what, the checks made while drafting, the
questions that arose, and how each was settled or why it is still open. The
normative statements are in
[`gaussian-basis.md`](../../formulation/basis/gaussian-basis.md),
[`molecular-integrals.md`](../../formulation/integrals/molecular-integrals.md),
and [`boys-function.md`](../../formulation/integrals/boys-function.md). These
notes cover both modules of the milestone, `basis` and `integrals`, because
their questions are entangled; there is no separate `notes/basis/` directory.

<a id="scope"></a>
## Scope

M2 defines Gaussian atomic-orbital basis functions and evaluates over them the
overlap, kinetic-energy, nuclear-attraction, and electron-repulsion integrals,
together with the Boys function on which the Coulomb integrals rest. The
molecule comes from the `system` module of M1. No method uses the integrals
yet; the core Hamiltonian, Fock matrices, and anything else of M3 are out of
scope.

The owner's decisions of 2026-12-08 fix the scope:

1. Formulation for general angular momentum $\ell$; verification up to
   $\ell = 6$.
2. Integrals over Cartesian Gaussians, transformed to real solid harmonics;
   both available in output. Real solid harmonics: definition, phase, and order
   as in Helgaker, Jørgensen, and Olsen (MEST), Chapter 6. Cartesian order
   lexicographic ($xx, xy, xz, yy, yz, zz$; in general by decreasing power of
   $x$, then of $y$).
3. Contraction coefficients refer to normalized primitives; contracted
   functions are renormalized.
4. Basis-set data from the Basis Set Exchange with provenance records;
   redistribution terms checked at import. In this milestone the import is
   designed, and no data is fetched. (Superseded on 2026-12-10: in part C
   the owner had STO-3G, 6-31G, cc-pVDZ, and 6-31G\* imported, version 1,
   [`basis.md`](../../design/basis.md#owner-decisions-of-2026-12-10), Q4
   and Q5.)
5. Electron-repulsion integrals by McMurchie–Davidson (Hermite Gaussians). An
   independent Obara–Saika reference in Python, with the Head-Gordon–Pople
   horizontal recurrence where useful, is the verification oracle.
6. Boys function: series plus asymptotic expansion with downward recursion, one
   algorithm for all scalar types; accuracy analysis per type; tabulated
   speed-ups later.
7. Output: full (unpacked) integral tensors in side-car files, symmetry
   `none`; 8-fold packing later.
8. No screening.
9. Executable `mahoqc-integrals`, using the `system` module for the molecule.

After review, the owner decided on 2026-12-09:

1. binary32 detects both underflow and overflow in the intermediates that can
   corrupt a result and reports `numerical_failure`; no scaled algorithm now.
   The guarantee is that of M1: binary32 refuses what it cannot compute within
   the stated bounds.
2. Real solid harmonics in the row order of MEST Table 6.3,
   $m = \ell, \ldots, -\ell$ ($p$: $x$, $z$, $y$). Confirmed.
3. Reading the Basis Set Exchange JSON format definition (its schema and
   format documentation only, never other code of the Basis Set Exchange) is
   authorized as an interface specification, within the limits of the
   QCSchema authorization; the redistribution terms of the data are checked at
   import and recorded in each provenance record.
4. $\ell \le 6$ accepted, above that `unsupported`; the unit name
   `dimensionless` for the overlap matrix. Confirmed.

## Sources consulted

| Source | What was read | Use |
| --- | --- | --- |
| [MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest), Chapter 6 (the 2012 paperback reprint, as recorded in the bibliography) | Section 6.4.2 and 6.4.3: Eqs. (6.4.13)–(6.4.23), (6.4.40)–(6.4.50), Table 6.3 and the caption of Fig. 6.1 | Complex and real solid harmonics, their phase, normalization, and the order of Table 6.3 |
| MEST, Chapter 9 | Sections 9.1–9.2 (Eqs. (9.1.3)–(9.1.13), (9.2.4), (9.2.10)–(9.2.15)); 9.3.3–9.3.4 (Eqs. (9.3.31), (9.3.37)); 9.4 (Eqs. (9.4.1)–(9.4.12)); 9.5.1 (Eqs. (9.5.1)–(9.5.10)); 9.8 (Eqs. (9.8.1)–(9.8.24), (9.8.35)–(9.8.43)); 9.9.1–9.9.3 (Eqs. (9.9.1)–(9.9.34)); the section headings of 9.10–9.14 | Primitive and contracted Gaussians; Gaussian product rule; Hermite Gaussians and the expansion coefficients; kinetic-energy integrals; the Boys function; McMurchie–Davidson Coulomb integrals; the place of Obara–Saika and other schemes in the book |
| [Boys (1950)](../../references/bibliography.md#boys-1950) | Pages 545–547 (page images): Eqs. (8)–(26) | Product center, $s$-type overlap, kinetic, nuclear-attraction, and electron-repulsion integrals; the function $F$ of Eq. (16) |
| [McMurchie and Davidson (1978)](../../references/bibliography.md#mcmurchie-davidson-1978) | Sections 1–4 and the beginning of 5: Eqs. (2.1)–(2.22), (3.1)–(3.14), (3.29)–(3.34), (4.1)–(4.10) | Normalization constant; Hermite expansion; Hermite Coulomb integrals $R_{NLM}$ and their recursion; nuclear-attraction and repulsion integrals |
| [Obara and Saika (1986)](../../references/bibliography.md#obara-saika-1986) | Sections I–II, the beginning of IV, and the Appendix: Eqs. (1)–(3), (20)–(22), (36)–(47), (A1)–(A2), (A12)–(A13), (A19)–(A20) | Normalization constant; the recurrences of the verification oracle |
| [Head-Gordon and Pople (1988)](../../references/bibliography.md#head-gordon-pople-1988) | Section II: Eqs. (6)–(18) | The vertical recurrence in their notation and the horizontal recurrence, Eqs. (17)–(18), for the oracle |
| [Loos (2026)](../../references/bibliography.md#loos-2026) | Section 4.3.1 (Eqs. (4.16)–(4.19)); Sections 5.1–5.3.3 (Eqs. (5.1)–(5.31)) | Notation: $\zeta$, $\eta$, $\vartheta$, and the Gaussian-product prefactor; primitive and contracted Gaussians; $s$-type integrals; the Gaussian (Laplace) transform of $1/r_{12}$ |

PDFs were read with `pdftotext -layout`; Boys (1950) is a scanned document and
was read from page images. Nothing was copied into the repository: every
derivation was written for MahoQC, and external equation numbers are cited
only. Equation numbers in parentheses are those of the cited source and are a
different namespace from MahoQC equation IDs.

The following standard mathematics is used without a source in the reading
list above and is stated as such where it is used: the Gaussian integral
$\int \exp(-p u^2) \mathrm{d}u = \sqrt{\pi/p}$; the Gaussian transform
$1/r = (2/\sqrt{\pi}) \int_0^{\infty} \exp(-q^2 r^2) \mathrm{d}q$ (also printed
as Loos (2026), Eq. (5.23), and Obara and Saika (1986), Eq. (24)); integration
by parts; the Leibniz rule; Markov-type tail estimates written out as integral
inequalities; and the concavity of the logarithm. No textbook of special
functions was opened, and none is cited.

<a id="checks-made-while-drafting"></a>
## Checks made while drafting

These checks were made with temporary scripts in `/tmp`, outside the
repository. They are evidence for the drafts, not the verification of
[`verification/basis.md`](../../verification/basis.md) and
[`verification/integrals.md`](../../verification/integrals.md), which was
then planned with programs under `tools/` that did not exist yet (they exist
now; see the implementation records of
[`verification/basis.md`](../../verification/basis.md#implementation-record)
and [`verification/integrals.md`](../../verification/integrals.md#implementation-record)).
Recorded on 2026-12-09.

1. **Real solid harmonics** (SymPy, exact). For every $\ell \le 6$ and
   $-\ell \le m \le \ell$, the polynomial of
   [`GBS-EQ-009`](../../formulation/basis/gaussian-basis.md#gbs-eq-009) with
   [`GBS-EQ-010`](../../formulation/basis/gaussian-basis.md#gbs-eq-010)
   equals the real or imaginary part of MEST, Eqs. (6.4.14)–(6.4.16), scaled by
   Eqs. (6.4.19)–(6.4.21); it is harmonic; and the Gaussian-weighted integrals
   of $\mathsf S_{\ell m} \mathsf S_{\ell m'}$ equal $\delta_{m m'}$ times that
   of $x^{2\ell}$. This covers `GBS-TR-003` and `GBS-TR-004` of the
   derivation. For the comparison with Table 6.3 of MEST see check 8; the
   order of its rows was read from the page.
2. **Exact sizes of the transformation coefficients.** For $\ell \le 6$, every
   coefficient $\mathsf U^{(\ell)}_{\mathbf a m}$ of
   [`GBS-EQ-015`](../../formulation/basis/gaussian-basis.md#gbs-eq-015) is
   $q_1 \sqrt{q_2}$ with reduced fractions $q_1$, $q_2$ whose numerators and
   denominators are at most 5280 in magnitude (Python `fractions`). The design
   relies on this ([`basis.md`](../../design/basis.md#solid-harmonic-transformation)).
3. **McMurchie–Davidson nuclear attraction** (mpmath, 40 digits). For six
   random primitive pairs with powers up to 2 per direction, rational exponents
   and centers, [`NAI-EQ-002`](../../formulation/integrals/molecular-integrals.md#nai-eq-002)
   evaluated with [`HER-EQ-004`](../../formulation/integrals/molecular-integrals.md#her-eq-004)–[`HER-EQ-013`](../../formulation/integrals/molecular-integrals.md#her-eq-013)
   agreed with an independent evaluation by the Gaussian transform of $1/r$
   and exact one-dimensional Gaussian moments, integrated numerically over the
   transform variable: largest relative difference $1.7 \times 10^{-39}$.
4. **McMurchie–Davidson electron repulsion** (mpmath, 40 digits).
   [`ERI-EQ-004`](../../formulation/integrals/molecular-integrals.md#eri-eq-004)
   for $(ss|ss)$ equals Boys (1950), Eq. (26), to all digits; for
   $(p_x s|ss)$ and $(ss|p_z p_y)$ it equals the derivative of Boys (1950),
   Eq. (26), with respect to the centers, obtained by central differences
   (relative differences $4 \times 10^{-25}$ and $7 \times 10^{-17}$, the
   size of the difference error).
5. **Boys function** (mpmath, 60 digits; quadrature of
   [`BOY-EQ-001`](../../formulation/integrals/boys-function.md#boy-eq-001) as
   the reference). For $0 \le n \le 24$ and $w \in \{0, 0.5, 3, 10, 25, 60\}$:
   the series [`BOY-EQ-005`](../../formulation/integrals/boys-function.md#boy-eq-005)
   with 400 terms agrees to $4 \times 10^{-34}$ relative; the bounds
   [`BOY-EQ-015`](../../formulation/integrals/boys-function.md#boy-eq-015)
   hold; the remainder of the asymptotic expansion obeys
   [`BOY-EQ-013`](../../formulation/integrals/boys-function.md#boy-eq-013)
   for $0 \le j < 30$; and [`BOY-EQ-014`](../../formulation/integrals/boys-function.md#boy-eq-014)
   holds where it applies.
6. **Boys function design figures** (mpmath, the algorithm of
   [`integrals.md`](../../design/integrals.md#boys-function) emulated at $p$
   bits with an unbounded exponent). For the revised switching rule
   ($w_p$ for the target $2^{-(p+3)}$; values 11, 21, 41, 91, 357) and every
   top order $n_{\max} \le 24$, on about 190 arguments at spacing $1/64$ on each side
   of the switching point and, for $p \le 113$, also on all multiples of $1/8$
   up to 20 above it and at $10^{3}, \ldots, 10^{6}$: the series stops at most
   at $k_e = 73, 93, 142, 321$, and 1276 (that is, after $k_e + 1$ terms) at
   $p = 24, 53, 113, 256, 1024$; the asymptotic sum has at most
   $J = n_{\max} + j = 24, 24, 44, 85$, and 318 terms; the loop index $j$ never
   exceeds $\lfloor w \rfloor$ (largest $j$: 3, 8, 24, 61, 294); and for
   $p \le 113$ the largest error of $\hat F_{n_{\max}}$ ($n_{\max} = 0, 12, 24$)
   against `mpmath.gammainc` at 3000 bits is 13.4, 15.0, and 15.2 units of
   $\varepsilon_p$. The ratio $\bar F / \mathcal L_{n_{\max}}$ of the design's
   rounding analysis is at most 1.0244 at and up to 5 above the switching
   points. The first draft gave the asymptotic counts as 24, 24, 43, 88, and
   324 for its switching rule ($w_p$ for $2^{-(p+1)}$); the review found 24,
   24, 44, 90, and 329, and the same emulation with the old rule reproduces
   exactly these values, so the draft's figures were wrong. The verification
   plan repeats the measurements over a dense grid.
7. **Hermite expansion** (SymPy, exact). For $a_x, b_x \le 3$ with rational
   exponents and centers, the sum of
   [`HER-EQ-003`](../../formulation/integrals/molecular-integrals.md#her-eq-003)
   with coefficients from the recurrences
   [`HER-EQ-004`](../../formulation/integrals/molecular-integrals.md#her-eq-004)–[`HER-EQ-006`](../../formulation/integrals/molecular-integrals.md#her-eq-006)
   (first raising $a_x$, then $b_x$) minus the product of the two Gaussians
   is zero after division by $\exp(-\zeta x_P^2)$; this is the check of
   `HER-TR-002` mentioned in the derivation.
8. **Table 6.3 of MEST.** The twelve polynomials for $\ell = 2, 3$ typed
   from the table were compared with [`GBS-EQ-009`](../../formulation/basis/gaussian-basis.md#gbs-eq-009)
   by SymPy: all equal. The typed list was a temporary aid and is not in the
   repository.
9. **Range of the Boys values** (mpmath, 50 digits). The largest $w$ with
   $\mathcal L_{n}(w) \ge t_{\min}$, found by bisection in $\ln w$, and
   checked to coincide with $F_n$ there ($F_n/\mathcal L_n = 1$ to the digits
   shown): binary32 ($t_{\min} = 2^{-126}$) 301 for $n = 24$, 502 for 20,
   1125 for 16, 4584 for 12, $8.2 \times 10^{4}$ for 8, $1.5 \times 10^{6}$
   for 6, $4.0 \times 10^{8}$ for 4, $1.3 \times 10^{15}$ for 2,
   $1.1 \times 10^{25}$ for 1, and none below the largest finite binary32
   value for $n = 0$; binary64 ($2^{-1022}$) $3.1 \times 10^{13}$ for
   $n = 24$; binary128 ($2^{-16382}$) $1.6 \times 10^{202}$ for $n = 24$.
10. **Post-factors of the range analysis** (SymPy, exact). For
    $\ell \le 6$, $\max_{\mathbf a} \mathcal C_{\mathbf a} = 1, 1, \sqrt{3}, \sqrt{15}, \sqrt{35}, \sqrt{105}, \sqrt{385}$
    and $\max_m \sum_{\mathbf a} \lvert \mathsf S^{\ell m}_{\mathbf a} \rvert = 1, 1, 2, 4, 8.94, 20.5, 47.1$,
    with $\mathsf S^{\ell m}_{\mathbf a}$ from
    [`GBS-EQ-009`](../../formulation/basis/gaussian-basis.md#gbs-eq-009) and
    [`GBS-EQ-010`](../../formulation/basis/gaussian-basis.md#gbs-eq-010).
11. **A binary32 range failure** (NumPy `float32` against mpmath at 60
    digits). $\mathcal R^{(0)}_{12,0,0}(\varpi, \mathbf X)$ with
    $\varpi = 100$ and $\mathbf X = (10, 0, 0)$, in the evaluation order of
    the design: reference $4.24504 \times 10^{-6}$, binary32
    $2.66824 \times 10^{-6}$, relative error 0.371; $F_{12}(10^{4}) = 6.84 \times 10^{-43}$
    is subnormal in binary32. This reproduces the review's example and is the
    case the range rule refuses.

<a id="questions-settled-while-writing"></a>
## Questions settled while writing

- **Symbols.** MEST and Loos (2026) write the exponents $\alpha$, $\beta$,
  $\gamma$, $\delta$, centers $\mathbf A, \ldots, \mathbf D$, the Boys function
  $F_m(x)$, and the Hermite Coulomb integrals $R_{tuv}$. Each of these letters
  has another meaning in MahoQC. The symbols chosen are in
  [`notation.md`](../../formulation/notation.md#gaussian-basis-functions-and-integrals)
  with the differences in its relation table. The Hermite Coulomb integral is
  $\mathcal R$ because $R$ is a position and $R_{AB}$ a distance. The review
  of 2026-12-09 found further clashes in the first draft, now removed: the
  prefactor $K_{ab}$ and the asymptotic truncation $K$ against the number of
  basis functions $K$ (now $\Xi_{ab}$ and $J$); the top Boys order $N$
  against the electron count (now $n_{\max}$, in the design); the unit
  roundoff $u$ against the Hermite index $u$ (now $\varepsilon_p$, in the
  design and verification documents); the series terms $\tau_{n,k}$ against
  the spin label $\tau$ (now $f_{n,k}$); the local constant
  $\mathcal A_{\ell m}$ against the set $\mathcal A_{\ell}$ (now
  $\mathcal B_{\ell m}$); the primitive index $h$ against the core
  Hamiltonian $h_{\mu\nu}$ (now $g'$ and $g_1, \ldots, g_4$); and the primitive
  count $G$ against the primitive Gaussian $G_{\mathbf a}$ (now
  $N_{\mathrm{prim}}$). The leading term $L_n$ became $\mathcal L_n$, so that
  it does not share its letter with the total angular momentum $L$.
- **Equation-ID prefixes.** Hermite Gaussians, their expansion coefficients,
  and the Hermite Coulomb integrals are shared by the overlap, kinetic,
  nuclear-attraction, and repulsion integrals and belong to none of `OVL`,
  `KIN`, `NAI`, `ERI`. The prefix `HER` is introduced for them. The
  assumptions shared by all integral topics carry the prefix `INT`
  (`INT-AS-001` to `INT-AS-003`); no equation uses `INT`. Both are registered
  in [`equation-id-prefixes.md`](../../provenance/equation-id-prefixes.md).
  The prefix `HCR` (core Hamiltonian) is not used: the core Hamiltonian is
  formed by the methods of M3.
- **What MEST fixes for the solid harmonics.** MEST fixes the definition,
  normalization, and phase by Eqs. (6.4.19)–(6.4.21) with the Condon–Shortley
  phase of Eq. (6.4.16). It does not prescribe an order of the functions of a
  shell for computation. Owner decision 2 takes the order from MEST; the only
  order MEST shows is that of Table 6.3 and Fig. 6.1, by decreasing $m$ from
  $\ell$ to $-\ell$, and that order is adopted. It is confirmed in the open
  questions below.
- **One normalization constant for every component.** With coefficients that
  refer to normalized primitives, the contracted radial function of a shell
  has one norm for all its Cartesian and solid-harmonic components
  ([`GBS-EQ-107`](../../derivations/basis/gaussian-basis-functions.md#gbs-eq-107),
  [`GBS-EQ-117`](../../derivations/basis/gaussian-basis-functions.md#gbs-eq-117)).
  Each Cartesian function is normalized by itself through
  $\mathcal C_{\mathbf a}$; Cartesian functions of one shell with $\ell \ge 2$
  are not mutually orthogonal, and that is not corrected.
- **Hermite Coulomb integrals as derivatives.** MEST, Eq. (9.9.9), and
  McMurchie and Davidson (1978), Eq. (3.13), define them as derivatives of the
  Boys function and state the recurrence. The formulation defines them by the
  recurrence, and the derivation proves that the recurrence gives the
  derivatives, which makes the order of application irrelevant
  ([`HER-EQ-154`](../../derivations/integrals/one-electron-integrals.md#her-eq-154)).
- **Which convergent series.** MEST, Eq. (9.8.11), is the Taylor series at
  zero, with alternating terms. The formulation uses instead the series
  [`BOY-EQ-005`](../../formulation/integrals/boys-function.md#boy-eq-005) of
  positive terms, obtained by iterating the downward recursion. Its terms
  never cancel, so its rounding error is bounded relative to the result for
  every argument; the Taylor series loses about $w / \ln 10$ decimal digits
  to cancellation at argument $w$.
- **Positive definiteness of the repulsion matrix.** The usual argument uses
  the Fourier transform of $1/r$. The derivation uses only the Gaussian
  transform and the Gaussian product rule
  ([`ERI-EQ-107`](../../derivations/integrals/electron-repulsion.md#eri-eq-107)),
  so that no further source is needed.

<a id="open-questions"></a>
## Open questions

The first draft listed six questions for the owner. All six are settled:
five by the owner's decisions of 2026-12-09 (see [Scope](#scope)) and
question 4 by the owner's decision of 2026-12-10; the numbering is kept
because other documents refer to it.

1. **Order of the solid-harmonic components.** Settled (owner decision 2 of
   2026-12-09): decreasing $m$, the row order of MEST Table 6.3, so that $p$
   functions are $x, z, y$
   ([`GBS-EQ-012`](../../formulation/basis/gaussian-basis.md#gbs-eq-012)).
2. **Largest angular momentum accepted by the implementation.** Settled
   (owner decision 4 of 2026-12-09): $\ell \le 6$, the verified range; larger
   $\ell$ is rejected with `unsupported`
   ([`basis.md`](../../design/basis.md#limits)).
3. **binary32 range for high angular momentum.** Settled (owner decision 1 of
   2026-12-09). The review showed that underflow, not only overflow, can
   corrupt a binary32 result without producing an infinity: a subnormal Boys
   value multiplied by $(2\varpi)^{n}$ gives a finite value of ordinary size
   with a large error (check 11). The design now checks every intermediate
   through which such an error can be amplified, states the criterion and the
   error bound that results, and refuses with `numerical_failure` what it
   cannot compute within that bound
   ([`integrals.md`](../../design/integrals.md#range-of-the-scalar-type)). A
   scaled form of the Hermite quantities is not adopted.
4. **Accuracy criterion for binary32 integrals.** Settled (owner decision of
   2026-12-10): binary32 integrals are accepted when their errors are within
   the proved a priori bounds of the design, the criterion the tests already
   apply; no tighter number is set. The largest measured error/bound ratio is
   0.144. The question was: as for the nuclear
   repulsion energy in M1, there is no stated requirement. The design gives a
   priori bounds relative to absolute-value sums, which can exceed the
   integral by orders of magnitude for high $\ell$ (cancellation);
   verification measures the errors
   ([`integrals.md`](../../verification/integrals.md#precision-per-scalar-type)).
   The owner decides once the measurements exist, as in M1.
5. **Unit name for dimensionless arrays.** Settled (owner decision 4 of
   2026-12-09): `dimensionless`, added to
   [`units-and-constants.md`](../../design/units-and-constants.md#unit-names)
   in the implementation stage
   ([`integrals.md`](../../design/integrals.md#changes-to-other-documents)).
6. **Basis Set Exchange terms and format.** Settled (owner decision 3
   of 2026-12-09, and decisions 5 and 6 of 2026-12-09 for the two drafting
   decisions below): the schema and format documentation of the Basis Set
   Exchange may be read as an interface specification
   ([`SOURCE_INDEPENDENCE.md`](../../../SOURCE_INDEPENDENCE.md), "Interface
   Specifications Maintained as Source"), and the redistribution terms are
   checked at import and recorded in each provenance record. What is confirmed
   at import, and the two drafting decisions that needed the owner (storing
   the file verbatim, decided on 2026-12-09: stored unchanged and read
   directly; embedding it at build time, decided on 2026-12-09: read from a
   data directory at run time instead), are listed in
   [`basis.md`](../../design/basis.md#what-the-owner-must-confirm).

## Decisions taken in drafting

Decisions beyond the owner's list are collected in the "Decisions made in
drafting" tables of [`basis.md`](../../design/basis.md#decisions-made-in-drafting)
and [`integrals.md`](../../design/integrals.md#decisions-made-in-drafting).
They are open to reversal by the owner.
