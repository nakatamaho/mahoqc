# Verification of `integrals`

Status: plan for milestone M2, written before implementation. It states how the
[`integrals`](../design/integrals.md) module and `mahoqc-integrals` are
verified against the formulations
[`molecular-integrals.md`](../formulation/integrals/molecular-integrals.md) and
[`boys-function.md`](../formulation/integrals/boys-function.md). What part A of
the implementation runs (the Boys function) is listed in the
[Implementation record](#implementation-record); the checks made while drafting are
recorded in the [notes](../notes/integrals/m2-integrals-notes.md#checks-made-while-drafting)
and are not verification evidence.

Symbols follow the design: $\varepsilon_p = 2^{-p}$ is the unit roundoff of a
$p$-bit type, $t_{\min}$ the range minimum, and $n_{\mathrm{rnd}}$ the
rounding count ([`integrals.md`](../design/integrals.md#precision)).

The three questions of [`README.md`](README.md) are kept apart. The production
algorithm is McMurchie–Davidson (owner decision 5); it is never validated
against another implementation of McMurchie–Davidson alone. The oracles below
use other mathematical routes.

<a id="source-fidelity"></a>
## Source fidelity

| Item | Source | Check |
| --- | --- | --- |
| Gaussian product rule ([`GPT-EQ-004`](../formulation/integrals/molecular-integrals.md#gpt-eq-004)) | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest), Eqs. (9.2.10)–(9.2.15); [Boys (1950)](../references/bibliography.md#boys-1950), Eqs. (10), (14), (15); [Loos (2026)](../references/bibliography.md#loos-2026), Eqs. (5.2)–(5.4) | Done while drafting |
| Hermite Gaussians and expansion coefficients ([`HER-EQ-001`](../formulation/integrals/molecular-integrals.md#her-eq-001)–[`HER-EQ-009`](../formulation/integrals/molecular-integrals.md#her-eq-009)) | MEST, Eqs. (9.4.1)–(9.4.12), (9.5.1)–(9.5.10); [McMurchie and Davidson (1978)](../references/bibliography.md#mcmurchie-davidson-1978), Eqs. (2.15)–(2.22) | Done while drafting; the prefactor convention (MahoQC includes $\Xi^{x}_{ab}$ in $E^{00}_0$, McMurchie and Davidson start from 1) is stated in the derivation |
| Hermite Coulomb integrals and recurrences ([`HER-EQ-010`](../formulation/integrals/molecular-integrals.md#her-eq-010)–[`HER-EQ-013`](../formulation/integrals/molecular-integrals.md#her-eq-013)) | MEST, Eqs. (9.9.9), (9.9.13)–(9.9.20); McMurchie and Davidson (1978), Eqs. (4.1)–(4.8) | Done while drafting |
| Nuclear attraction and repulsion ([`NAI-EQ-002`](../formulation/integrals/molecular-integrals.md#nai-eq-002), [`ERI-EQ-004`](../formulation/integrals/molecular-integrals.md#eri-eq-004)) | MEST, Eqs. (9.9.32)–(9.9.34); McMurchie and Davidson (1978), Eqs. (3.14), (3.30)–(3.34); Boys (1950), Eqs. (17), (26) | Done while drafting, including the sign $(-1)^{t'+u'+v'}$ and the reduced exponent $\vartheta$ |
| Kinetic energy ([`KIN-EQ-002`](../formulation/integrals/molecular-integrals.md#kin-eq-002)) | MEST, Eqs. (9.3.31), (9.3.37); Boys (1950), Eq. (11); Loos (2026), Eq. (5.19) | Done while drafting |
| Boys function ([`BOY-EQ-001`](../formulation/integrals/boys-function.md#boy-eq-001)–[`BOY-EQ-016`](../formulation/integrals/boys-function.md#boy-eq-016)) | MEST, Eqs. (9.8.1)–(9.8.24); Boys (1950), Eq. (16) | Done while drafting |
| Obara–Saika recurrences of the oracle | [Obara and Saika (1986)](../references/bibliography.md#obara-saika-1986), Eqs. (1), (3), (13)–(15), (22), (37), (39), (44)–(47), (A2), (A12), (A13), (A19)–(A21), Table I (confirmation of the ket form of Eq. (39) only); [Head-Gordon and Pople (1988)](../references/bibliography.md#head-gordon-pople-1988), Eqs. (6), (10), (12)–(15), and (17) as the primitive horizontal step (Eq. (18) is its contracted form; the step from position 3 to 4 is described in the text); [Boys (1950)](../references/bibliography.md#boys-1950), Eqs. (16), (17), (25), (26) for oracle 1 | Done: term-by-term check by the oracle reviewer, 2026-12-09 (oracle reviewer, 2026-12-09); citations corrected after review (one-electron analogue of HGP (17)) |

<a id="mathematical-correctness"></a>
## Mathematical correctness

Three symbolic programs (SymPy, exact arithmetic; numerical parts with
`mpmath` and labelled as such), each with a header that states its source and
target equation IDs and its assumptions, registered with CTest and skipped
(status 77) without SymPy:

- `tools/symbolic/verify_hermite.py`: `GPT-TR-001`, `HER-TR-001` to
  `HER-TR-003` of [`hermite-gaussians.md`](../derivations/integrals/hermite-gaussians.md),
  as listed in their records.
- `tools/symbolic/verify_integrals.py`: `OVL-TR-001`, `KIN-TR-001`,
  `HER-TR-004`, `HER-TR-005`, `NAI-TR-001` of
  [`one-electron-integrals.md`](../derivations/integrals/one-electron-integrals.md)
  and `ERI-TR-001` to `ERI-TR-003` of
  [`electron-repulsion.md`](../derivations/integrals/electron-repulsion.md).
- `tools/symbolic/verify_boys.py`: `BOY-TR-001` to `BOY-TR-005` of
  [`boys-function.md`](../derivations/integrals/boys-function.md). The
  inequalities [`BOY-EQ-013`](../formulation/integrals/boys-function.md#boy-eq-013),
  [`BOY-EQ-014`](../formulation/integrals/boys-function.md#boy-eq-014), and
  [`BOY-EQ-017`](../formulation/integrals/boys-function.md#boy-eq-017) are
  checked numerically at 100 digits on a grid; that is a numerical check, not
  a proof, and is reported as such.

<a id="independent-oracles"></a>
## Independent oracles

All oracles are Python programs under `tools/reference/`, written from the
formulation and the cited papers, not from any other program, and they do not
call MahoQC. They work in `mpmath` at a precision chosen per comparison (at
least twice the working precision of the compared type, and 100 digits for
binary128).

1. **Exact integrals for low angular momentum** (SymPy). Overlap and kinetic
   energy of two primitives with powers up to 3 per direction, rational
   exponents and centers: exact integration of the defining integrals
   [`OVL-EQ-003`](../formulation/integrals/molecular-integrals.md#ovl-eq-003)
   and [`KIN-EQ-003`](../formulation/integrals/molecular-integrals.md#kin-eq-003)
   (Gaussian moments, no Hermite expansion). For $s$ functions also the
   nuclear attraction and repulsion in the closed forms of Boys (1950),
   Eqs. (17) and (26), with $F_0$ through `erf` ([`BOY-EQ-016`](../formulation/integrals/boys-function.md#boy-eq-016)).
2. **Gaussian-transform quadrature** (`mpmath`). Nuclear attraction and
   repulsion of primitives by [`HER-EQ-151`](../derivations/integrals/one-electron-integrals.md#her-eq-151):
   for a fixed transform variable $q$, the spatial integrals factor into one-
   or two-dimensional Gaussian moments of polynomials, evaluated in closed
   form in rounded `mpmath` arithmetic at the oracle precision plus guard
   digits; the remaining integral over $q \in [0, \infty)$ is computed by
   `mpmath.quad`. The integrand is divided by its absolute companion (the
   same integral with every shift replaced by its absolute value and $u^k$ by
   $\lvert u \rvert^k$, an upper bound of the integral of the absolute value
   of the integrand), because the convergence test of `mpmath.quad` is
   absolute; break points are placed at the square roots of the exponents,
   of $\zeta$, $\eta$, and $\varpi$, and at $1/\lVert \mathbf X \rVert$. A
   value is accepted only if the quadrature error estimate is at most
   $10^{-(d+5)}$ times the larger of the value and the companion, with $d$
   the requested digits. No Hermite Gaussian and no Boys function is used.
   A drafting version agreed with McMurchie–Davidson to
   $1.7 \times 10^{-39}$ for nuclear attraction (notes, check 3). The
   oracle is implemented in `tools/reference/integral_oracles/transform.py`.
3. **Obara–Saika reference** (owner decision 5). Primitive overlap
   (Obara and Saika (1986), Eq. (A2) with (22)), kinetic energy
   (Eqs. (A12)–(A13)), nuclear attraction (Eqs. (A19)–(A21)), and repulsion
   (vertical recurrence Eq. (39), applied to the bra and, with the electrons
   exchanged, to the ket, with Eqs. (37) and (44)–(47)). The horizontal
   recurrence of Head-Gordon and Pople (1988), Eq. (17) at $m = 0$ (their
   Eq. (18) is the contracted form), moves angular momentum from position 1
   to 2 of the repulsion integral; the same step from position 3 to 4 is
   described in the text of that paper. For the overlap and the nuclear
   attraction the oracle uses the one-electron analogue of HGP Eq. (17),
   which follows from $(x - B_x) = (x - A_x) + (A_x - B_x)$ and holds for
   any multiplicative operator. It does not hold for the kinetic energy,
   where the operator acts on the second function; there the second
   function is raised by Eq. (A12) with the two functions exchanged, which
   follows from the symmetry
   [`KIN-EQ-103`](../derivations/integrals/one-electron-integrals.md#kin-eq-103).
   The Boys values it needs come from
   [Boys function references](#boys-function-references), not from
   MahoQC's algorithm. The oracle is implemented in
   `tools/reference/integral_oracles/obara_saika.py` for primitive
   Cartesian functions; contraction, normalization of contracted functions,
   and the solid-harmonic transformation are applied by the test generator
   with the generator of [`basis.md`](basis.md#transformation-matrices).
   This oracle shares the formulation of the functions with MahoQC but no
   step of the McMurchie–Davidson route.

   Each value of oracle 3 is verified by double evaluation: it is computed
   with $g$ guard digits (default 50, at least 10) and again with $g + d$,
   and the two must agree to $d$ digits, $\lvert x - y \rvert \le 10^{-d} \lvert y \rvert$,
   otherwise the oracle raises an error. A value that
   fails this test is accepted only as a zero at precision $d$: both values
   at most $10^{-d} C$ and $\lvert x - y \rvert \le 10^{-d} C$, with $C$
   the Cauchy–Schwarz bound of the value
   ($\sqrt{[a|a][b|b]}$, $\sqrt{[a|T|a][b|T|b]}$,
   $\sum_C \lvert Z_C \rvert \sqrt{[a|r_C^{-1}|a][b|r_C^{-1}|b]}$,
   $\sqrt{[ab|ab][cd|cd]}$). The loss of digits depends on the input
   (exponents, distances, $\ell$), not on $d$, so the difference of the two
   values measures the error of the first. With $g = 50$ the measured loss
   for $\ell \le 6$ per function is at most 41 digits for the one-electron
   integrals with exponent ratios up to $10^{10}$ and centers up to 20 bohr
   apart, and at most 45 digits for the repulsion with exponent ratios up
   to $2 \times 10^5$ (0.05 and $10^4$) and centers up to 20 bohr apart; an
   exponent ratio of $10^8$ (0.01 and $10^6$) loses 52 to 66 digits in the
   repulsion and needs a larger guard, which the verification detects.

The three oracles are cross-checked against one another before they are
used, by `tools/reference/integral-oracles.py --self-check` (quick: 30
digits and a reduced sample; full: 50 digits and the complete sample, plus
two nuclear-attraction and two repulsion cases at 100 digits, the precision
of the binary128 references, which pass with the same guard). Oracle 3 is
checked against oracle 1 for low $\ell$ exactly (rational cofactors) and
through its `mpmath` path (single integrals and the one-electron blocks,
unnormalized and normalized), and against oracle 2 for nuclear attraction
and repulsion up to $\ell = 6$ on sampled components, including one, two,
and four centers and tight and diffuse exponents. Two values $x$ and $y$
agree if $\lvert x - y \rvert \le 10^{-(d-10)} \max(\lvert x \rvert, \lvert y \rvert)$;
a component whose two values are both below
$10^{-(d-10)} S$ is zero at this precision (for example by symmetry) and
must differ by at most that amount, with $S$ the absolute companion of
oracle 2 for nuclear attraction and repulsion and the largest magnitude of
the comparison group otherwise. The self-check also checks the Boys
references, the unit norm of normalized primitives, the exact symmetry
[`KIN-EQ-103`](../derivations/integrals/one-electron-integrals.md#kin-eq-103)
of the kinetic integrals, the eight permutations of
[`ERI-EQ-005`](../formulation/integrals/molecular-integrals.md#eri-eq-005),
and the double-evaluation verification of oracle 3 itself (a case that
loses about 33 digits must be refused with 10 guard digits and accepted
with 50; a symmetry zero computed as rounding noise must be accepted as a
zero). Every oracle-3 value of the self-check is verified. The self-check
runs in two worker processes by default (`--jobs`); the quick mode takes
about two minutes, the full mode about 70 minutes with two processes.
Deliberately planted errors in the recurrences, the verification, and the
Boys references were each detected (oracle review of 2026-12-09).

<a id="boys-function-references"></a>
## Boys function references

- Reference values: `mpmath.quad` of
  [`BOY-EQ-001`](../formulation/integrals/boys-function.md#boy-eq-001), and
  independently `mpmath.gammainc` through
  [`BOY-EQ-008`](../formulation/integrals/boys-function.md#boy-eq-008) and
  `mpmath.erf` for $n = 0$; the three must agree to the reference precision
  before a value is used.
- Grid: top orders $0 \le n_{\max} \le 30$; $w = 0$; $w$ on a logarithmic
  grid from $10^{-30}$ to $10^{6}$, 40 points per decade, extended to the
  largest finite value of the type for binary32; the integers and
  half-integers up to 400; the switching points $2n_{\max} + 1$ and $w_p$ of
  [`integrals.md`](../design/integrals.md#boys-function), each with its
  neighbours one unit in the last place away in the working type; and, for
  each type and $n_{\max}$, the largest argument with
  $F_{n_{\max}}(w) \ge t_{\min}$ (for binary32 and $n_{\max} = 24$ about
  301) with its neighbours. (Clarified in implementation, M2 part A: for
  each IEEE type also 16 arguments at which $\exp(-w)$ is a subnormal number
  and not zero, about $(87.3, 104.0)$, $(708.4, 745.1)$, and
  $(11355.1, 11433.5)$ for binary32, binary64, and binary128, so that the
  terms of the tolerance for such an exponential and the measurement of the
  elementary function below are exercised in every IEEE type.)
- Expected outcome: where the reference satisfies
  $F_{n_{\max}}(w) \ge t_{\min} (1 + b)$, with $b$ the bound below,
  `boys_function` returns `true`; where
  $F_{n_{\max}}(w) < t_{\min} (1 - b)$, it returns `false`; in between, either
  is accepted, but returned values must satisfy the tolerance. Returning
  values outside the tolerance is a failure in every case.
- Tolerance (algorithmic plus floating-point): the per-order bound of the
  design's error analysis, including the terms for an exponential below the
  smallest normal number, evaluated by the generator for each point with the
  number of terms the algorithm takes there, and with the argument taken as the
  stored value (no argument error). It is relative, and it is applied only
  where values are returned, so no value below $t_{\min}$ is compared.
  (Clarified in implementation, M2 part A: the test evaluates the bound from
  the term counts of each call; the generator emulates the algorithm at $p$
  bits and gives the largest $k_e$ and $J$ per type and $n_{\max}$, and the
  test requires every call to stay within them and the branch taken to
  follow the switching rule.)
- Loop bound and truncation: on the same grid, a test build that reports the
  index $j$ of the asymptotic branch checks $j \le \lfloor w \rfloor$, and
  the generator checks that the true $r_j(w)$ at that $j$ is at most
  $2^{-(p+2)} (1 + (2j + 8)\varepsilon_p)$, as proved in the design. The term
  counts of the design ($k_e$, $J$) are recomputed and compared.
- Measurement of the elementary function: the error of `math::exp(-w)`
  against MPFR for each IEEE type on the same grid, relative where the result
  is normal and absolute where it is below the smallest normal number; the
  assumptions $\varepsilon_E \le 4\varepsilon_p$ and
  $4\varepsilon_p t_{\min}$ of the design fail the test if violated.
- Properties: $F_n$ decreasing in $n$ and in $w$ on the grid, and the bounds of
  [`BOY-EQ-015`](../formulation/integrals/boys-function.md#boy-eq-015).

<a id="implementation-correctness"></a>
## Implementation correctness

All tests run for every enabled real type, in the plain and the hostile
environment ([`README.md`](README.md#hostile-environment)). Expected values
come from a generator, `tools/reference/integrals-test-values.py`, which uses
the oracles above.

### Primitive integrals

- Overlap, kinetic, and nuclear attraction for every pair of angular momenta
  $\ell_a, \ell_b \le 6$, all component combinations, at three geometries
  (one center; two centers 1.4 bohr apart along a general direction; two
  centers 6 bohr apart) and two exponent pairs ($0.3$ and $1.7$; $50$ and
  $0.05$), against oracle 3; for $\ell \le 3$ also against oracle 1.
- Repulsion: every shell quartet with $\ell_a + \ell_b + \ell_c + \ell_d \le 8$
  and all components, at a general four-center geometry; for each
  $\ell = 4, 5, 6$, quartets with that $\ell$ on one, two, and four centers,
  all components for at least one quartet of each kind and 200 sampled
  component combinations for the others; against oracle 3, and for 50 sampled
  integrals against oracle 2.
- Repulsion with widely different exponents: quartets with
  $\ell = 4, 5, 6$ on two and on four centers in which the exponents of the
  bra and the ket pair are $10^{4}$ and $0.05$ (all four combinations of
  tight and diffuse pairs), against oracle 3 and, for 20 sampled integrals,
  oracle 2, in binary64, binary128, and `mpfr`; in binary32 each of these
  integrals either agrees within the bound of [Tolerances](#tolerances) or the
  block is refused with `numerical_failure`, and which of the two occurs is
  compared with the generator's evaluation of the range rule.
- Nuclei at the product center and at a Gaussian center (the zero-argument
  path of the Boys function).

<a id="range-checks"></a>
### Range checks

These tests exercise [Range of the scalar type](../design/integrals.md#range-of-the-scalar-type)
of the design. Each refused case checks the error kind, the location, and the
message, including the quantity named; each accepted case checks the values
against oracle 3 within the bound of [Tolerances](#tolerances), including its
absolute term.

- Boys values below $t_{\min}$: in binary32, a repulsion block with
  $L = 12$, $\vartheta = 100\ \mathrm{bohr}^{-2}$, and
  $\lVert \mathbf X_{PQ} \rVert = 10$ bohr, and one with $L = 24$,
  $\vartheta = 3\ \mathrm{bohr}^{-2}$, and
  $\lVert \mathbf X_{PQ} \rVert = 15$ bohr, are refused (`Boys function`); the
  same blocks in binary64 are accepted.
- Overflow: in binary32, a block with $L = 24$ and
  $\varpi = 100\ \mathrm{bohr}^{-2}$, with $\lVert \mathbf X \rVert$ small
  enough for the Boys values to stay in range (for example 0.1 bohr), is
  refused (`power of 2 varpi`).
- Underflow of the powers: in binary32, a block with $L = 24$ and
  $\vartheta = 0.01\ \mathrm{bohr}^{-2}$ is refused (`power of 2 varpi`).
- Underflow of the expansion coefficients: in binary32, an overlap of two
  $\ell = 6$ primitives on different centers with exponents $10^{3}$ is
  refused (`Hermite coefficient`).
- Prefactors that underflow: in binary32, the overlap, kinetic energy, nuclear
  attraction, and repulsion of $s$ primitives with exponent $10^{4}$ on two
  centers 5 bohr apart are accepted, with values zero or below $t_{\min}$
  within the absolute term; a case with a prefactor below $t_{\min}$ and a
  cofactor above $2^{p}$, for example two $\ell = 6$ primitives with exponent
  100 on centers 2 bohr apart, is refused (`prefactor cofactor`).
- Exact zeros and cancellations are not refused: in every type, high-$\ell$
  blocks with both primitives of a pair on one center, a nucleus at the
  product center, and a pair with $\tilde E^{11}_0 = 1/(2\zeta) + X_{Pa} X_{Pb} = 0$
  exactly ($\zeta = 1/2$, $X_{Pa} = -X_{Pb} = 1$) are accepted.
- Non-finite quantities: in binary32, exponents of $2 \times 10^{38}$, whose
  sum overflows (`pair quantity`), and exponents of $10^{18}$ on centers
  $2 \times 10^{10}$ bohr apart, whose Boys argument overflows
  (`Boys argument`), are refused with `numerical_failure` at the location of
  the shell, not with `internal_error`.
- The rule itself: a unit test of the check applied to quantities of one,
  two, three, and many terms, with terms that are exactly zero, in range, and
  below $t_{\min}$, and with values just above and just below $n_q t_{\min}$,
  in every type, including `mpfr` with its $t_{\min} = 2^{p} n_{\min}$.
- The executable: one input of each refused kind in binary32 gives an error
  document with `status` `error`, kind `numerical_failure`, and exit status 1.

### Contracted and solid-harmonic integrals

- Contracted integrals of shells with three primitives and coefficients of
  both signs, against contractions of oracle-3 primitive integrals formed
  by the test generator.
- Solid-harmonic blocks for every pair and for sampled quartets up to
  $\ell = 6$ against the generator's transformation of oracle-3 Cartesian
  blocks.

<a id="invariants"></a>
### Invariants

These checks use no reference values:

- $S$, $T$, $V$ symmetric; the stored repulsion tensor invariant under the
  eight permutations of [`ERI-EQ-005`](../formulation/integrals/molecular-integrals.md#eri-eq-005)
  exactly (by construction), and an independent call of
  `primitive_repulsion` for each of the eight orders of a primitive quartet
  agrees within the floating-point bound.
- Every element of the repulsion tensor is written: the positions that the
  copying enumerates for the canonical quartets are generated by the internal
  function that the copying uses and compared with all $K^4$ offsets, for
  bases of one to four shells with mixed $\ell$, including repeated shells
  and quartets with $i = j$, $k = l$, or $ij = kl$; every offset occurs, and
  positions of different canonical quartets are disjoint. In addition, the NaN
  fill of the design is checked to leave no NaN after `compute_integrals`, for
  bases whose integrals include many exact zeros by symmetry (for example a
  water molecule in its symmetry plane with $p$ and $d$ functions), so that a
  missed position whose true value is zero is detected.
- Unit diagonal of $S$ for both kinds
  ([`GBS-EQ-018`](../formulation/basis/gaussian-basis.md#gbs-eq-018)); the
  solid-harmonic diagonal block of each shell is the identity; for
  $\ell \le 1$ the Cartesian and solid-harmonic integrals are equal up to the
  permutation $x, y, z \to x, z, y$.
- Positive definiteness of $S$ and $T$ (smallest eigenvalue by
  `linalg::symmetric_eigen` positive), and positive semidefiniteness of the
  $K^2 \times K^2$ matrix of repulsion integrals
  ([`ERI-EQ-108`](../derivations/integrals/electron-repulsion.md#eri-eq-108)):
  smallest eigenvalue at least minus the floating-point bound times its
  norm; the Cauchy–Schwarz inequality element by element.
- Translation of all nuclei by a common vector leaves every integral unchanged
  within the bound; a rotation by 90 degrees about the $z$ axis maps
  Cartesian components to Cartesian components with signs, and the integrals
  accordingly.
- Analytic special cases with a single normalized $s$ primitive of exponent
  $\xi$ on a nucleus of charge $Z$: $S = 1$, $T = 3\xi/2$,
  $V = -2Z\sqrt{2\xi/\pi}$, and $(ss|ss) = 2\sqrt{\xi/\pi}$, from
  [`OVL-EQ-003`](../formulation/integrals/molecular-integrals.md#ovl-eq-003),
  [`KIN-EQ-003`](../formulation/integrals/molecular-integrals.md#kin-eq-003),
  [`NAI-EQ-002`](../formulation/integrals/molecular-integrals.md#nai-eq-002)
  with $F_0(0) = 1$, and [`ERI-EQ-004`](../formulation/integrals/molecular-integrals.md#eri-eq-004),
  derived for this plan and checked by `verify_integrals.py`.

<a id="tolerances"></a>
### Tolerances

Every tolerance states its kind ([`scalar-types.md`](../design/scalar-types.md),
"Thresholds and tolerances"). Comparisons with an oracle are floating-point
plus algorithmic tolerances: the bound
$(2 n_{\mathrm{rnd}} \varepsilon_p + \varepsilon_{\mathrm{in}}) \bar I + 11 \, t_{\min} N_{\mathrm{comb}} \Gamma$
of [`integrals.md`](../design/integrals.md#range-of-the-scalar-type), with
$n_{\mathrm{rnd}}$ counted for the evaluation order and $\bar I$ (the absolute
companion) evaluated by a bound
evaluator in `tools/reference/` that applies the formulation's equations to
absolute values in `mpmath`. The bound evaluator implements the formulation,
not MahoQC's code, and its use is for tolerances only, never as an oracle of
values. No tolerance is a bare constant.

<a id="precision-per-scalar-type"></a>
## Precision per scalar type

For the regression molecules and for the high-$\ell$ inline cases, the errors
of binary32, binary64, and binary128 are measured against `mpfr` at 512 bits,
element by element, and recorded here as the largest
$\lvert \hat I - I \rvert / \bar I$ (compared with
$n_{\mathrm{rnd}} \varepsilon_p + \varepsilon_{\mathrm{in}}$ and with the
general bound) and the largest
$\lvert \hat I - I \rvert / \lvert I \rvert$ over elements with
$\lvert I \rvert \ge 10^{-3} \bar I$, together with the distribution of
$\bar I / \lvert I \rvert$. Cases in which binary32 reports a range error
([`integrals.md`](../design/integrals.md#range-of-the-scalar-type)) are listed
with the quantity named; for the regression molecules none is expected.
The owner decides on an accuracy criterion for binary32 from these data
([open question 4](../notes/integrals/m2-integrals-notes.md#open-questions)).

<a id="black-box-comparison"></a>
## Black-box comparison

Planned, under [`SOURCE_INDEPENDENCE.md`](../../SOURCE_INDEPENDENCE.md#black-box-numerical-validation):
one or two external quantum chemistry programs are run as black boxes on the
inputs of the regression cases, values only. The record states the program,
version, input, units, and the requested observables. Function order and
phase conventions of another program are not read from its source; where its
documentation does not state them, only quantities that do not depend on
order and phase are compared: the eigenvalues of $S$, of $T$, of $V$, and of
the $K^2 \times K^2$ repulsion matrix, their traces, and the Frobenius norms
of each matrix and tensor. A disagreement follows the route of
[`AGENTS.md`](../../AGENTS.md) ("Black-box external validation"); external
agreement is recorded as a cross-check, not as verification of the
formulation.

<a id="regression-cases-and-samples"></a>
## Regression cases and samples

### Regression cases (`regressions/M000002/`)

All cases run `mahoqc-integrals`. Molecules come from
[`regressions/molecules/`](../../regressions/README.md) or are added there with
a provenance record. References are self references (they detect changes; the
evidence is the verification above), except where stated. Reference files are
kept small: a case lists a scalar type only if its stored references stay
below about 5 MB, and `mpfr` (text side-car files) only for the small cases.

| Case | Molecule | Basis, functions | $K^{\mathrm{cart}}$, $K^{\mathrm{sph}}$ | Types |
| --- | --- | --- | --- | --- |
| `integrals-h2-sto3g` | `h2.xyz` | `sto-3g`, both | 2, 2 | binary64, binary32, binary128, mpfr-256 |
| `integrals-water-sto3g` | `water.xyz` | `sto-3g`, both | 7, 7 | binary64, binary32, binary128, mpfr-256 |
| `integrals-water-631g` | `water.xyz` | `6-31g`, both | 13, 13 | binary64, binary32, binary128 |
| `integrals-water-ccpvdz` | `water.xyz` | `cc-pvdz`, spherical | –, 24 | binary64, binary32 |
| `integrals-h-s-analytic` | `h.xyz` | inline, one $s$ primitive, both | 1, 1 | binary64, binary32, binary128, mpfr-256 |
| `integrals-h2-inline-d` | `h2.xyz` | inline $s$ and $d$ on each atom, both | 14, 12 | binary64, binary32, binary128 |
| `integrals-h2-inline-f` | `h2.xyz` | inline $f$ on each atom, two primitives, both | 20, 14 | binary64, binary32 |
| `integrals-h-inline-l6` | `h.xyz` | inline $\ell = 6$, two primitives, spherical | –, 13 | binary64, binary128 |

Every array quantity is compared element by element with an absolute
tolerance per scalar type, the bound of [Tolerances](#tolerances) for the
largest element of the case, rounded up to two digits; the comparison
specification states this in its justification, as the M1 cases do. The
counts and the shell list of `results.basis` are compared exactly. The
analytic values of `integrals-h-s-analytic` are also checked against the
closed forms of [Invariants](#invariants) by the module tests. Cases that need
imported data (`sto-3g`, `6-31g`, `cc-pvdz`) are added after the data is
committed.

### Samples (`samples/M000002/`)

| Sample | Shows |
| --- | --- |
| `water-sto3g-integrals` | A named basis set with an XYZ geometry; both kinds; side-car files in an output directory with a given prefix |
| `h2-inline-d-shells` | Inline shells in bohr, solid-harmonic functions only, all arrays inline |
| `water-ccpvdz-mpfr` | `mpfr` at 256 bits with text side-car files |

<a id="implementation-record"></a>
## Implementation record

Part A of the M2 implementation provides the Boys function and the thresholds
of the range checks
([`boys.hpp`](../../modules/integrals/include/mahoqc/integrals/boys.hpp));
the integrals, the oracles, and `mahoqc-integrals` are part B. The tests of
part A pass (2026-12-09) in the configurations listed in the
[record of `basis`](basis.md#implementation-record):

| Test (CTest name) | File | Plan items |
| --- | --- | --- |
| `symbolic-boys` | [`verify_boys.py`](../../tools/symbolic/verify_boys.py) | [Mathematical correctness](#mathematical-correctness): `BOY-TR-001` to `BOY-TR-005`; the inequalities numerically, reported as such |
| `integrals-boys` | [`test_boys.cpp`](../../modules/integrals/tests/test_boys.cpp) | [Boys function references](#boys-function-references): values, expected outcome of the range check, loop bound and term counts, measurement of `exp`, properties; the thresholds and the defects |

`integrals-boys` also runs in the hostile environment. Its references are in
the text data file
[`boys-references.txt`](../../modules/integrals/tests/data/boys-references.txt),
whose path CMake passes to the test as its first argument, regenerated with
`python3 tools/reference/boys-test-values.py --data > modules/integrals/tests/data/boys-references.txt`
(about 45 minutes on six processors shared with other jobs; on 2026-12-09 a
second generation reproduced the file, 4.9 MB, byte for byte). The format is line-oriented; lines starting with `#` are
comments, and the other lines are of two kinds:

- `point <table> <mantissa> <exponent> <F_0> ... <F_30>`: the argument
  $w = \mathrm{mantissa} \cdot 2^{\mathrm{exponent}}$, with an integer
  mantissa exact in every type that uses the table, and $F_0(w)$ to
  $F_{30}(w)$ as decimal text at the generator precision (36 significant
  digits for the IEEE types, 100 for `mpfr`; `0` for a value below the range
  of the types of the table). The tables are `shared` (binary32, binary64,
  binary128), `binary32-extension`, `binary32`, `binary64`, `binary128`,
  `mpfr-grid`, and `mpfr` (both for `mpfr` at 256 bits); within a table $w$
  increases.
- `terms <type> <nmax> <largest k_e> <largest J>`: the largest term counts of
  the algorithm, emulated by the generator at $p$ bits with operations
  rounded to nearest, over the points of the type (`binary32`, `binary64`,
  `binary128`, `mpfr-256`), for each top order $0 \le n_{\max} \le 30$.

The generator computes every value by `mpmath.quad` and `mpmath.gammainc`
(and `mpmath.erf` for $n = 0$) and stops unless they agree; it checks the
properties, including $F_n \le \mathcal L_n$, on the references and, emulating
the asymptotic branch at $p$ bits, the loop bound $j \le \lfloor w \rfloor$
and the bound of the true $r_j(w)$. The test evaluates the tolerance of the
plan from the term counts of each call, and checks: the branch taken against
the rule $w \ge \max(2n_{\max} + 1, w_p)$, with $w_p$ computed in the test
from the integer formula; every $k_e$ and $J$ within the generator's largest
counts for the type and top order, and the largest counts over the points
equal to them; the counts for $n_{\max} \le 24$ within the figures of the
design ("Cost"); and the bounds of
[`BOY-EQ-015`](../formulation/integrals/boys-function.md#boy-eq-015) on the
computed values, $F_n \le \mathcal L_n$ included for $w > 0$, with the
monotonicity in $n$ and in $w$ along each table.

The grid is that of the plan for the IEEE types, with the arguments of the
clarification above at which $\exp(-w)$ is subnormal. For `mpfr` the
references are for 256 bits on a coarser grid: 4 points per decade from
$10^{-30}$ to $10^{6}$, every eighth integer up to 400, all integers and
half-integers from 40 to 120, which cover the arguments below and above the
switching point $w_p = 91$ of 256 bits, where the series takes the most
terms, and the switching point 91 with its neighbours one unit in the last
place away.
It is coarser elsewhere because of the generation time: each `mpfr` value is
computed at 160 and 115 digits and costs several times an IEEE value, and the
plan's full grid would multiply the generation time. The comparison with the
references runs only at 256 bits, the precision of CTest; at another `mpfr`
precision the test reports that it is skipped. The measurement of `exp`
against MPFR, on the same arguments as the values and including at least 16
subnormal results per IEEE type, runs only in builds with `mpfr`.

Not yet done: everything of this plan outside the Boys function, including
the unit test of the range rule ([Range checks](#range-checks)) and the
executable.
