# Verification of `integrals`

Status: milestone M2. The plan was written before implementation; it states
how the [`integrals`](../design/integrals.md) module and `mahoqc-integrals` are
verified against the formulations
[`molecular-integrals.md`](../formulation/integrals/molecular-integrals.md) and
[`boys-function.md`](../formulation/integrals/boys-function.md). The module,
the executable, the symbolic programs, the oracles, and the tests exist, and
their results are recorded in the [Implementation record](#implementation-record)
(part A, the Boys function), its [part B](#implementation-record-part-b) (the
integrals and `mahoqc-integrals`), and its [part C](#implementation-record-part-c)
(regression cases and samples). The [precision per scalar type](#precision-per-scalar-type)
of the regression cases and the [black-box comparison](#black-box-comparison)
are recorded as well. The checks made while drafting are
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
(Clarified in implementation, M2 part B, and after its review: both modes
are long checks with the CTest label `long`, registered only in a build
configured with `-DMAHOQC_ENABLE_LONG_TESTS=ON`; see
[`README.md`](README.md#test-run-time) and the
[Implementation record](#implementation-record-part-b).)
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
  (Amended for the test run-time decision (2026-12-10): the test of the
  default run, `integrals-boys`, reads a representative grid, a subset of
  this grid, because the full grid took up to 130 s per run in the Debug
  build with sanitizers and four types, beyond the limit of about 30 s of
  [`README.md`](README.md#test-run-time). It keeps every switching point
  with its neighbours, every largest argument in range with its neighbours,
  the subnormal exponentials, $w = 0$, and the largest binary32 value, and
  thins the regular part of the grid; see the
  [implementation record](#implementation-record). The full grid is the long
  check `integrals-boys-full-grid`, which runs the same test program on the
  references of the full grid, written by the generator into the build tree.)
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

(Clarified in implementation, M2 part B, after the owner decision of
2026-12-09 on the test run time: the references are representative cases,
not exhaustive grids. Every shell pair, quartet type, geometry, exponent
set, and special case named below is present, with all component
combinations where a pair has at most 9 of them (a quartet at most 16) and
a random sample with a fixed seed otherwise, as listed in the
[Implementation record](#implementation-record-part-b); "all components"
and "200 sampled" below are read in this sense. The hostile-environment runs
compare a subset of the references, because they test the independence of
the numerical context from the environment, not the accuracy.)

<a id="primitive-integrals"></a>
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
  (Clarified in implementation, M2 part B, after its review: the cases are
  $(\ell 0|\ell 0)$ for $\ell = 4, 5, 6$ with a tight pair, both exponents
  $10^{4}$, and a diffuse pair, both exponents 0.05, in all four
  combinations for the bra and the ket, (tight-tight|tight-tight),
  (tight-tight|diffuse-diffuse), (diffuse-diffuse|tight-tight), and
  (diffuse-diffuse|diffuse-diffuse), so that $\zeta \ll \eta$ and
  $\zeta \gg \eta$ both occur; on two centers, each pair on one center, and
  on four centers, where a tight pair is on two centers 0.054 bohr apart so
  that its prefactor stays in range and binary64 is not refused. In
  addition, the quartets in which each pair has one tight and one diffuse
  exponent, in the four orders, are kept. Each quartet has 4 sampled
  components, one of them against oracle 2 (48 such integrals in all), and
  one `mpfr` quartet (tight-tight|diffuse-diffuse) is added.)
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
  (Clarified in implementation, M2 part B, after its review: with
  $\vartheta = 0.01$, $\lVert \mathbf X_{PQ} \rVert = 0.108$ bohr, the value
  $\mathcal R^{(n)}_{000} = (-2\vartheta)^n F_n$ falls below $t_{\min}$ at
  $n = 22$, one order before the power does, so this case is refused at
  `Hermite Coulomb integral`; it is kept with that quantity (two $\ell = 6$
  primitives of exponent 0.010009765625 on each center). The underflow of
  the power itself is tested with $\vartheta = 0.0048828125$, where the power
  is the first to fall below $t_{\min}$, at $n = 19$.)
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
- Every check (clarified in implementation, M2 part B, after its review):
  for every range check of the evaluation whose removal changes the outcome
  of some input, a primitive or block case in binary32 in which it is the
  check that refuses, with the quantity named in the message, and the same
  case accepted with a finite value in the wider types. The cases were found
  with a mutation harness in a scratch copy, which removes one check at a
  time (and all checks of one quantity name) and runs the tests; every such
  mutant fails `integrals-range`. The checks that no input can make the
  first to refuse, because an earlier or a later check of the same quantity
  name refuses whenever they would, are listed with the argument in the
  [Implementation record](#implementation-record-part-b). The final checks
  of `compute_integrals` (the finiteness of the solid-harmonic blocks and
  the NaN check of the fill, with its `internal_error` message) are tested
  directly.
- Quantity names in the reference data (clarified in implementation, M2
  part B, after its review): for every primitive value and contracted block
  whose expected outcome is not "accepted" for a type, the generator writes
  the quantities whose checks its bound evaluator finds refused or
  undecided, and a refusal must name one of them; the numbers of values
  expected accepted, refused, and either per type are written to the data
  and compared with those the tests read.
- The rule itself: a unit test of the check applied to quantities of one,
  two, three, and many terms, with terms that are exactly zero, in range, and
  below $t_{\min}$, and with values just above and just below $n_q t_{\min}$,
  in every type, including `mpfr` with its $t_{\min} = 2^{p} n_{\min}$.
- The executable: one input of each refused kind in binary32 gives an error
  document with `status` `error`, kind `numerical_failure`, and exit status 1.
- Heavy-atom basis sets (owner decision of 2026-12-10): the refusal in
  binary32 at `prefactor cofactor` is the specified outcome and is checked as
  such, by the executable test and by the regression cases of
  [Regression cases and samples](#regression-cases-and-samples).

<a id="contracted-and-solid-harmonic-integrals"></a>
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
with the quantity named; for the regression molecules none is expected, and
none occurred ([record](#precision-record-2026-12-10)).
Decided by the owner on 2026-12-10: binary32 integrals are accepted when their errors are within the proved a priori bounds of the design (the tolerances of these tests); no tighter number is set
([open question 4](../notes/integrals/m2-integrals-notes.md#open-questions)).

<a id="precision-record-2026-12-10"></a>
### Record: regression cases (2026-12-10)

Made on 2026-12-10 for every case of
[`regressions/M000002/`](../../regressions/M000002/README.md) that writes
arrays (nine cases; `integrals-zn2-sto3g` writes an error document and has
no arrays) by
[`integrals-precision-per-type.py`](../../tools/reference/integrals-precision-per-type.py):

```text
nice -n 19 python3 tools/reference/integrals-precision-per-type.py \
    --bin-dir build/pi-full-release/bin --work-dir <scratch outside the repository> \
    --json <scratch>/all.json
```

- **Build.** GCC 15.2.0, Release, all four types (binary128 and `mpfr` on,
  MPFR 4.2.2, MPLAPACK f1575f6), source revision 591a941; the working tree
  held uncommitted changes to documentation and tools only, none under
  `modules/`, `apps/`, or `cmake/` (the outputs record
  `591a9418fe97f2297cff53f7383d1e35ab5c99d4-modified`). Python 3.14.4 with
  mpmath 1.3.0 for the bound evaluator.
- **Runs.** The input of each case unchanged except `numerics`, written by
  the regression harness (`run_case` of `tools/mahoqc_regression/tree.py`)
  for the tags `binary32`, `binary64`, `binary128`, and `mpfr-512`; the
  `mpfr` precision is the run-time input member
  `numerics.precision_bits` = 512
  ([`input-output-schema.md`](../design/input-output-schema.md), "Numerics"). Every
  type is run for every case, including types for which the case stores no
  self reference (for example binary128 of `integrals-water-ccpvdz` and
  binary32 of `integrals-h-inline-l6`). All 36 runs wrote a success
  document: **binary32 reported no range error in any case**. The outputs,
  182 MB, stayed in the scratch directory and are not in the repository.
- **Reference and statistics.** Each value is compared with the value of
  the `mpfr` run at 512 bits, both read exactly through the side-car reader
  of the harness (`tools/mahoqc_regression/quantities.py`), element by
  element over every array of `results.cartesian` and `results.spherical`,
  including the elements that symmetry copies. $\bar I$ and the a priori
  bound of each element are those of [Tolerances](#tolerances), computed as
  in part B ([Measured errors](#implementation-record-part-b)) by
  [`integral_bounds.py`](../../tools/reference/integral_bounds.py) for every
  element, without the term for the rounding of an oracle reference (the
  error of the 512-bit reference is below $2^{-400}$ of these bounds).
  Elements with $I = 0$ in the reference are not counted in the relative
  error; elements with $0 < \lvert I \rvert \le 2^{-448} \bar I$ (zero in
  exact arithmetic, nonzero only by the rounding of the reference) are
  counted as $\approx 0$.
- **Time.** 95 minutes, almost all in the bound evaluator (for example
  39 minutes for the repulsion integrals of `integrals-znh-sto3g`), at the
  lowest priority under a load average of 10 to 24.

**Result.** **No element exceeds its a priori bound** in any case, array, or
type. The largest ratio of an error to its bound is 0.057 (overlap of
`integrals-water-631g`, binary64). In each cell below: the largest
$\lvert \hat I - I \rvert / \bar I$ in units of $\varepsilon_p$; the largest
ratio of $\lvert \hat I - I \rvert$ to the bound; the largest
$\lvert \hat I - I \rvert / \lvert I \rvert$ over the elements with
$\lvert I \rvert \ge 10^{-3} \bar I$ ("none" when no element qualifies).
Each is the larger of the Cartesian and the solid-harmonic arrays; the
element counts are given as Cartesian / solid-harmonic, or one number for a
case with solid-harmonic functions only. Case names omit the prefix
`integrals-`.

| Case | Quantity | Elements | binary32 | binary64 | binary128 |
| --- | --- | --- | --- | --- | --- |
| `h2-sto3g` | $S$ | 4 / 4 | 1.34; 0.012; $8 \times 10^{-8}$ | 4; 0.035; $4.4 \times 10^{-16}$ | 5; 0.044; $4.8 \times 10^{-34}$ |
| `h2-sto3g` | $T$ | 4 / 4 | 0.565; 0.004; $2.7 \times 10^{-7}$ | 0.803; 0.0051; $4.7 \times 10^{-16}$ | 0.394; 0.0025; $2 \times 10^{-34}$ |
| `h2-sto3g` | $V$ | 4 / 4 | 1.76; 0.0039; $1.1 \times 10^{-7}$ | 2.46; 0.0048; $2.7 \times 10^{-16}$ | 2.59; 0.0038; $2.5 \times 10^{-34}$ |
| `h2-sto3g` | $(\mu\nu \vert \lambda\sigma)$ | 16 / 16 | 4.85; 0.0074; $2.9 \times 10^{-7}$ | 14; 0.02; $1.6 \times 10^{-15}$ | 7.22; 0.0087; $7 \times 10^{-34}$ |
| `water-sto3g` | $S$ | 49 / 49 | 4.98; 0.04; $3 \times 10^{-7}$ | 4; 0.028; $4.4 \times 10^{-16}$ | 5; 0.027; $4.8 \times 10^{-34}$ |
| `water-sto3g` | $T$ | 49 / 49 | 1.01; 0.0067; $6 \times 10^{-6}$ | 0.528; 0.0041; $3.2 \times 10^{-15}$ | 0.509; 0.0035; $7.9 \times 10^{-33}$ |
| `water-sto3g` | $V$ | 49 / 49 | 3.19; 0.0059; $2.6 \times 10^{-7}$ | 3.42; 0.0063; $4.6 \times 10^{-16}$ | 6.25; 0.0095; $6 \times 10^{-34}$ |
| `water-sto3g` | $(\mu\nu \vert \lambda\sigma)$ | 2401 / 2401 | 8.01; 0.015; $1.6 \times 10^{-6}$ | 14; 0.01; $1.6 \times 10^{-15}$ | 9.05; 0.0088; $9.7 \times 10^{-34}$ |
| `water-631g` | $S$ | 169 / 169 | 4.18; 0.045; $2.6 \times 10^{-7}$ | 6.17; 0.057; $6.9 \times 10^{-16}$ | 6; 0.056; $6.2 \times 10^{-34}$ |
| `water-631g` | $T$ | 169 / 169 | 1.49; 0.011; $3.3 \times 10^{-6}$ | 1.49; 0.01; $1 \times 10^{-14}$ | 1.89; 0.013; $8 \times 10^{-33}$ |
| `water-631g` | $V$ | 169 / 169 | 7.72; 0.0097; $4.6 \times 10^{-7}$ | 8.73; 0.012; $9.7 \times 10^{-16}$ | 6.62; 0.01; $6.4 \times 10^{-34}$ |
| `water-631g` | $(\mu\nu \vert \lambda\sigma)$ | 28561 / 28561 | 14.4; 0.018; $2.2 \times 10^{-6}$ | 15.2; 0.018; $5.5 \times 10^{-15}$ | 12.2; 0.012; $4.3 \times 10^{-33}$ |
| `water-ccpvdz` | $S$ | 576 | 10.2; 0.047; $1.2 \times 10^{-5}$ | 5.99; 0.034; $3.7 \times 10^{-14}$ | 6.99; 0.041; $6.6 \times 10^{-33}$ |
| `water-ccpvdz` | $T$ | 576 | 1.6; 0.0099; $1.1 \times 10^{-5}$ | 1.57; 0.0098; $1.8 \times 10^{-14}$ | 2.29; 0.012; $2 \times 10^{-32}$ |
| `water-ccpvdz` | $V$ | 576 | 5.22; 0.0097; $8 \times 10^{-6}$ | 3.69; 0.0072; $8.7 \times 10^{-15}$ | 6.22; 0.0088; $6.8 \times 10^{-33}$ |
| `water-ccpvdz` | $(\mu\nu \vert \lambda\sigma)$ | 331776 | 45.4; 0.021; $8.1 \times 10^{-5}$ | 78.9; 0.013; $1.6 \times 10^{-13}$ | 20.8; 0.011; $6.4 \times 10^{-32}$ |
| `h-s-analytic` | $S$ | 1 / 1 | 1; 0.012; $6 \times 10^{-8}$ | 2; 0.023; $2.2 \times 10^{-16}$ | 2; 0.023; $1.9 \times 10^{-34}$ |
| `h-s-analytic` | $T$ | 1 / 1 | 0.547; 0.005; $9.8 \times 10^{-8}$ | 0.547; 0.005; $1.8 \times 10^{-16}$ | 0.547; 0.005; $1.6 \times 10^{-34}$ |
| `h-s-analytic` | $V$ | 1 / 1 | 1.66; 0.0043; $9.9 \times 10^{-8}$ | 3.29; 0.0074; $3.6 \times 10^{-16}$ | 1.32; 0.0022; $1.3 \times 10^{-34}$ |
| `h-s-analytic` | $(\mu\nu \vert \lambda\sigma)$ | 1 / 1 | 1.77; 0.0038; $1.1 \times 10^{-7}$ | 6.08; 0.012; $6.8 \times 10^{-16}$ | 2.77; 0.0041; $2.7 \times 10^{-34}$ |
| `h2-inline-d` | $S$ | 196 / 144 | 4.9; 0.043; $2.9 \times 10^{-7}$ | 5.29; 0.036; $1.7 \times 10^{-15}$ | 4.22; 0.036; $5.4 \times 10^{-34}$ |
| `h2-inline-d` | $T$ | 196 / 144 | 1.21; 0.0069; $4.1 \times 10^{-7}$ | 1.09; 0.006; $3 \times 10^{-15}$ | 0.609; 0.0034; $1.8 \times 10^{-33}$ |
| `h2-inline-d` | $V$ | 196 / 144 | 3.42; 0.0074; $4.4 \times 10^{-7}$ | 2.62; 0.0044; $1.3 \times 10^{-15}$ | 1.87; 0.0028; $1.6 \times 10^{-33}$ |
| `h2-inline-d` | $(\mu\nu \vert \lambda\sigma)$ | 38416 / 20736 | 6.44; 0.011; $7.4 \times 10^{-6}$ | 6.01; 0.0069; $1.3 \times 10^{-14}$ | 4.58; 0.0051; $1.4 \times 10^{-32}$ |
| `h2-inline-f` | $S$ | 400 / 196 | 2.04; 0.011; $5.9 \times 10^{-7}$ | 4.3; 0.023; $1.8 \times 10^{-15}$ | 1.71; 0.0099; $1.2 \times 10^{-33}$ |
| `h2-inline-f` | $T$ | 400 / 196 | 0.536; 0.0025; $5.3 \times 10^{-6}$ | 1.2; 0.0057; $1 \times 10^{-14}$ | 0.557; 0.0027; $5.5 \times 10^{-33}$ |
| `h2-inline-f` | $V$ | 400 / 196 | 0.719; 0.0012; $3.4 \times 10^{-7}$ | 0.859; 0.0013; $9 \times 10^{-16}$ | 0.567; 0.00068; $4.9 \times 10^{-34}$ |
| `h2-inline-f` | $(\mu\nu \vert \lambda\sigma)$ | 160000 / 38416 | 0.808; 0.00092; $1.4 \times 10^{-6}$ | 1.71; 0.0018; $4.4 \times 10^{-15}$ | 1.42; 0.0013; $1.7 \times 10^{-33}$ |
| `h-inline-l6` | $S$ | 169 | 1.42; 0.0059; $1.2 \times 10^{-6}$ | 1.63; 0.0067; $2.7 \times 10^{-15}$ | 0.813; 0.0034; $6.7 \times 10^{-34}$ |
| `h-inline-l6` | $T$ | 169 | 0.236; 0.00089; $3.9 \times 10^{-7}$ | 0.451; 0.0017; $2.6 \times 10^{-15}$ | 0.261; 0.00099; $1.4 \times 10^{-33}$ |
| `h-inline-l6` | $V$ | 169 | 0.11; 0.00018; $2.7 \times 10^{-6}$ | 0.218; 0.00032; $6.8 \times 10^{-15}$ | 0.18; 0.00022; $8.6 \times 10^{-33}$ |
| `h-inline-l6` | $(\mu\nu \vert \lambda\sigma)$ | 28561 | 0.00561; $5.5 \times 10^{-6}$; none | 0.0106; $9.8 \times 10^{-6}$; none | 0.00913; $7.5 \times 10^{-6}$; none |
| `znh-sto3g` | $S$ | 400 / 361 | 6; 0.05; $3.4 \times 10^{-6}$ | 4.85; 0.031; $1.1 \times 10^{-14}$ | 5.29; 0.042; $4.5 \times 10^{-33}$ |
| `znh-sto3g` | $T$ | 400 / 361 | 1.42; 0.0097; $1.2 \times 10^{-5}$ | 1.07; 0.0072; $2.8 \times 10^{-14}$ | 1.01; 0.0073; $1.5 \times 10^{-32}$ |
| `znh-sto3g` | $V$ | 400 / 361 | 5.73; 0.013; $4.4 \times 10^{-6}$ | 5.49; 0.01; $9.6 \times 10^{-15}$ | 5.77; 0.007; $4.7 \times 10^{-33}$ |
| `znh-sto3g` | $(\mu\nu \vert \lambda\sigma)$ | 160000 / 130321 | 9.47; 0.015; $3.5 \times 10^{-5}$ | 14; 0.013; $6.9 \times 10^{-14}$ | 13.4; 0.015; $7.7 \times 10^{-32}$ |

The repulsion integrals of `integrals-h-inline-l6` have no element with
$\lvert I \rvert \ge 10^{-3} \bar I$: every nonzero element has
$\bar I / \lvert I \rvert \ge 10^{4}$ (and the $\approx 0$ elements are
zero in exact arithmetic), and their errors are at most
$0.011 \, \bar I \varepsilon_p$ in every type. The
largest ratios $\bar I / \lvert I \rvert$, between $10^{8}$ and $10^{9}$, occur in the repulsion
integrals of `integrals-water-ccpvdz` and `integrals-h-inline-l6`.

Distribution of $\bar I / \lvert I \rvert$ by decade (the column $10^{k}$
counts the elements with $10^{k} \le \bar I / \lvert I \rvert < 10^{k+1}$;
the binary64 evaluation of $\bar I$ never fell below $\lvert I \rvert$ by
more than its rounding; $\approx 0$ and $0$ as above):

| Case | Quantity | Functions | $10^{0}$ | $10^{1}$ | $10^{2}$ | $10^{3}$ | $10^{4}$ | $10^{5}$ | $10^{6}$ | $10^{7}$ | $10^{8}$ | $\approx 0$ | $0$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `h2-sto3g` | $S$ | cartesian | 4 |  |  |  |  |  |  |  |  |  |  |
| `h2-sto3g` | $S$ | spherical | 4 |  |  |  |  |  |  |  |  |  |  |
| `h2-sto3g` | $T$ | cartesian | 4 |  |  |  |  |  |  |  |  |  |  |
| `h2-sto3g` | $T$ | spherical | 4 |  |  |  |  |  |  |  |  |  |  |
| `h2-sto3g` | $V$ | cartesian | 4 |  |  |  |  |  |  |  |  |  |  |
| `h2-sto3g` | $V$ | spherical | 4 |  |  |  |  |  |  |  |  |  |  |
| `h2-sto3g` | $(\mu\nu \vert \lambda\sigma)$ | cartesian | 16 |  |  |  |  |  |  |  |  |  |  |
| `h2-sto3g` | $(\mu\nu \vert \lambda\sigma)$ | spherical | 16 |  |  |  |  |  |  |  |  |  |  |
| `water-sto3g` | $S$ | cartesian | 27 |  |  |  |  |  |  |  |  |  | 22 |
| `water-sto3g` | $S$ | spherical | 27 |  |  |  |  |  |  |  |  |  | 22 |
| `water-sto3g` | $T$ | cartesian | 7 | 14 | 2 | 4 |  |  |  |  |  |  | 22 |
| `water-sto3g` | $T$ | spherical | 7 | 14 | 2 | 4 |  |  |  |  |  |  | 22 |
| `water-sto3g` | $V$ | cartesian | 31 |  |  |  |  |  |  |  |  |  | 18 |
| `water-sto3g` | $V$ | spherical | 31 |  |  |  |  |  |  |  |  |  | 18 |
| `water-sto3g` | $(\mu\nu \vert \lambda\sigma)$ | cartesian | 1013 | 216 |  | 16 |  |  |  |  |  | 24 | 1132 |
| `water-sto3g` | $(\mu\nu \vert \lambda\sigma)$ | spherical | 1013 | 216 |  | 16 |  |  |  |  |  | 24 | 1132 |
| `water-631g` | $S$ | cartesian | 93 |  |  |  |  |  |  |  |  |  | 76 |
| `water-631g` | $S$ | spherical | 93 |  |  |  |  |  |  |  |  |  | 76 |
| `water-631g` | $T$ | cartesian | 41 | 38 | 14 |  |  |  |  |  |  |  | 76 |
| `water-631g` | $T$ | spherical | 41 | 38 | 14 |  |  |  |  |  |  |  | 76 |
| `water-631g` | $V$ | cartesian | 101 | 4 |  |  |  |  |  |  |  |  | 64 |
| `water-631g` | $V$ | spherical | 101 | 4 |  |  |  |  |  |  |  |  | 64 |
| `water-631g` | $(\mu\nu \vert \lambda\sigma)$ | cartesian | 11973 | 2204 | 632 | 16 | 48 |  |  |  |  | 56 | 13632 |
| `water-631g` | $(\mu\nu \vert \lambda\sigma)$ | spherical | 11973 | 2204 | 632 | 16 | 48 |  |  |  |  | 56 | 13632 |
| `water-ccpvdz` | $S$ | spherical | 212 | 20 | 4 |  |  | 2 |  |  |  | 6 | 332 |
| `water-ccpvdz` | $T$ | spherical | 110 | 98 | 22 | 4 | 4 |  |  |  |  | 6 | 332 |
| `water-ccpvdz` | $V$ | spherical | 216 | 50 | 32 | 12 | 2 |  |  |  |  |  | 264 |
| `water-ccpvdz` | $(\mu\nu \vert \lambda\sigma)$ | spherical | 55728 | 51812 | 33436 | 12772 | 2664 | 416 | 80 | 16 | 16 | 204 | 174632 |
| `h-s-analytic` | $S$ | cartesian | 1 |  |  |  |  |  |  |  |  |  |  |
| `h-s-analytic` | $S$ | spherical | 1 |  |  |  |  |  |  |  |  |  |  |
| `h-s-analytic` | $T$ | cartesian | 1 |  |  |  |  |  |  |  |  |  |  |
| `h-s-analytic` | $T$ | spherical | 1 |  |  |  |  |  |  |  |  |  |  |
| `h-s-analytic` | $V$ | cartesian | 1 |  |  |  |  |  |  |  |  |  |  |
| `h-s-analytic` | $V$ | spherical | 1 |  |  |  |  |  |  |  |  |  |  |
| `h-s-analytic` | $(\mu\nu \vert \lambda\sigma)$ | cartesian | 1 |  |  |  |  |  |  |  |  |  |  |
| `h-s-analytic` | $(\mu\nu \vert \lambda\sigma)$ | spherical | 1 |  |  |  |  |  |  |  |  |  |  |
| `h2-inline-d` | $S$ | cartesian | 76 |  |  |  |  |  |  |  |  |  | 120 |
| `h2-inline-d` | $S$ | spherical | 26 | 2 |  |  |  |  |  |  |  | 4 | 112 |
| `h2-inline-d` | $T$ | cartesian | 26 | 50 |  |  |  |  |  |  |  |  | 120 |
| `h2-inline-d` | $T$ | spherical | 20 | 8 |  |  |  |  |  |  |  |  | 116 |
| `h2-inline-d` | $V$ | cartesian | 56 | 20 |  |  |  |  |  |  |  |  | 120 |
| `h2-inline-d` | $V$ | spherical | 16 | 14 | 2 |  |  |  |  |  |  |  | 112 |
| `h2-inline-d` | $(\mu\nu \vert \lambda\sigma)$ | cartesian | 3736 | 4816 | 1864 | 160 |  |  |  |  |  |  | 27840 |
| `h2-inline-d` | $(\mu\nu \vert \lambda\sigma)$ | spherical | 354 | 1370 | 1460 | 788 | 228 | 16 |  |  |  | 52 | 16468 |
| `h2-inline-f` | $S$ | cartesian | 100 | 12 |  |  |  |  |  |  |  |  | 288 |
| `h2-inline-f` | $S$ | spherical | 14 | 14 |  |  |  |  |  |  |  | 16 | 152 |
| `h2-inline-f` | $T$ | cartesian | 8 | 56 | 40 | 8 |  |  |  |  |  |  | 288 |
| `h2-inline-f` | $T$ | spherical |  | 20 | 8 |  |  |  |  |  |  | 16 | 152 |
| `h2-inline-f` | $V$ | cartesian | 40 | 44 | 18 | 10 |  |  |  |  |  |  | 288 |
| `h2-inline-f` | $V$ | spherical |  | 16 | 4 | 8 |  |  |  |  |  | 16 | 152 |
| `h2-inline-f` | $(\mu\nu \vert \lambda\sigma)$ | cartesian | 1024 | 7952 | 15424 | 11220 | 4254 | 302 | 16 |  |  |  | 119808 |
| `h2-inline-f` | $(\mu\nu \vert \lambda\sigma)$ | spherical |  | 72 | 398 | 1546 | 3226 | 1750 | 256 |  |  | 2016 | 29152 |
| `h-inline-l6` | $S$ | spherical | 3 | 10 |  |  |  |  |  |  |  | 28 | 128 |
| `h-inline-l6` | $T$ | spherical |  | 13 |  |  |  |  |  |  |  | 28 | 128 |
| `h-inline-l6` | $V$ | spherical |  |  | 13 |  |  |  |  |  |  | 30 | 126 |
| `h-inline-l6` | $(\mu\nu \vert \lambda\sigma)$ | spherical |  |  |  |  | 169 | 1508 | 1756 | 504 | 64 | 3140 | 21420 |
| `znh-sto3g` | $S$ | cartesian | 96 | 4 |  |  |  |  |  |  |  |  | 300 |
| `znh-sto3g` | $S$ | spherical | 61 | 4 |  |  |  |  |  |  |  | 4 | 292 |
| `znh-sto3g` | $T$ | cartesian | 41 | 27 | 28 | 4 |  |  |  |  |  |  | 300 |
| `znh-sto3g` | $T$ | spherical | 21 | 16 | 22 | 6 |  |  |  |  |  | 2 | 294 |
| `znh-sto3g` | $V$ | cartesian | 142 | 8 | 4 |  |  |  |  |  |  |  | 246 |
| `znh-sto3g` | $V$ | spherical | 95 | 6 | 6 |  | 4 | 2 | 2 |  |  |  | 246 |
| `znh-sto3g` | $(\mu\nu \vert \lambda\sigma)$ | cartesian | 19372 | 4980 | 2688 | 716 | 172 | 36 |  |  |  |  | 132036 |
| `znh-sto3g` | $(\mu\nu \vert \lambda\sigma)$ | spherical | 10697 | 5328 | 2752 | 792 | 240 | 68 | 24 | 8 |  |  | 110412 |

<a id="black-box-comparison"></a>
## Black-box comparison

Under [`SOURCE_INDEPENDENCE.md`](../../SOURCE_INDEPENDENCE.md#black-box-numerical-validation),
an external quantum chemistry program is run as a black box on the inputs of
the regression cases, values only. The record states the program, version,
input, units, and observables. Function order and phase conventions of
another program are not read from its source. The order is taken from its
user documentation where that states it; phases, and the order where it is
not stated, are determined from the overlap and kinetic-energy matrices of
both programs alone. In addition, quantities that do not depend on order and
phase are compared. A disagreement follows the route of
[`AGENTS.md`](../../AGENTS.md) ("Black-box external validation"); external
agreement is recorded as a cross-check, not as verification of the
formulation.

### Record: PySCF 2.15.1 (2026-12-10)

Owner decision of 2026-12-10: one program, PySCF. The comparison is made by
[`tools/blackbox/compare-integrals.py`](../../tools/blackbox/compare-integrals.py)
(added in the commit that records this comparison). It is not part of CTest, because PySCF is not a
dependency of MahoQC.

- **Program.** PySCF 2.15.1 with NumPy 2.5.5 under Python 3.14.4, used
  through its documented user interface only. The user-guide page
  "Molecular structure" (`https://pyscf.org/user/gto.html`) was read, and
  the generated API reference of `pyscf.gto`
  (`https://pyscf.org/pyscf_api_docs/pyscf.gto.html`) was read for
  statements about the interface only, both on 2026-12-10. No source code,
  package internals, or "[source]" link was read.
- **MahoQC.** `mahoqc-integrals` built from main `ae4eb60` (the executable
  has not changed since `d0177da`), binary64, on the inputs of nine cases of
  `regressions/M000002/`: the eight of part C and `integrals-znh-sto3g`
  (`integrals-zn2-sto3g` expects an error and has no arrays).
- **Geometry and units.** The tool reads the XYZ file of each case itself
  and checks it against the geometry that MahoQC echoes. It converts the
  coordinates from angstrom to bohr with the CODATA 2022 Bohr radius of
  [`units-and-constants.md`](../design/units-and-constants.md) and gives
  them to PySCF in bohr, so PySCF's conversion constant does not enter.
  Point nuclei.
- **Basis.** Both programs get the same exponents and coefficients: those
  of the repository's BSE file or of the inline shells, passed to PySCF as
  decimal text in the NWChem format, one shell per coefficient column as in
  [`basis.md`](../design/basis.md#shells-from-basis-set-data). The SHA-256
  of the file must equal the value pinned in its provenance record, the
  value in the MahoQC output, and the hash of the file MahoQC read. The
  shell list and the function counts are checked against the MahoQC
  output.
- **Cartesian and solid-harmonic functions.** A PySCF molecule is built
  with Cartesian functions for the Cartesian arrays and with spherical
  functions for the solid-harmonic arrays; the function counts confirm the
  choice. PySCF's documentation states that its Cartesian functions are
  normalized only for $s$ and $p$, whereas MahoQC normalizes every
  Cartesian function ([`GBS-EQ-018`](../formulation/basis/gaussian-basis.md#gbs-eq-018)).
  The Cartesian PySCF arrays are therefore rescaled by their own overlap
  diagonal $D$, $A \to D^{-1/2} A D^{-1/2}$. This makes the PySCF overlap
  diagonal one by construction, while the MahoQC overlap diagonal is tested
  as a property of [`GBS-EQ-018`](../formulation/basis/gaussian-basis.md#gbs-eq-018).
- **Function correspondence.** The PySCF functions are mapped to MahoQC's by
  one signed permutation. The shell order is that of the PySCF user guide.
  The components and their signs are matched with $S$ and $T$ alone on a
  calibration system of three atoms at a geometry without symmetry, which
  both programs compute. For every angular momentum used (Cartesian
  $\ell \le 3$, solid-harmonic $\ell \le 3$ and $\ell = 6$) the matched order
  equals the documented one and every sign is $+1$. In each case, every
  shell's rows of $S$ and $T$ must agree under the map; a shell that does
  not is reported and left out of the elementwise comparison. No shell was.
- **Checks.** (a) The symmetry of $S$, $T$, $V$ and the 8-fold symmetry of
  the repulsion integrals, on both sides. (b) Every element of the four
  arrays after the map. (c) The eigenvalues, trace, and Frobenius norm of
  each array, the repulsion integrals as the $K^2 \times K^2$ matrix $M$.
  (d) The generalized eigenvalues of $(T, S)$, $(V, S)$, $(T + V, S)$, and
  $(M, S \otimes S)$. These are invariant under any nonsingular change of
  basis, so they tie all arrays to one basis.
- **Thresholds.** Let $b$ be the binary64 element tolerance of the case for
  the array ([Tolerances](#tolerances)), the a-priori bound for its largest
  element. The tool assumes that $b$ bounds every element of each program;
  PySCF's accuracy is not documented, so for PySCF this is an assumption.
  An element then disagrees if the difference exceeds the a-priori bound
  $2b$. For the rescaled Cartesian arrays the bound is enlarged by the
  rescaling factors and the error of $D$. The norm-wise checks use Weyl's
  inequality and a first-order perturbation bound for the generalized
  eigenvalues, from the Frobenius norm of the elementwise bounds. They add
  a rounding model of the eigensolvers and sums, $(2n + 4) \cdot 2\varepsilon_{53}$
  times the scale of the quantity, for a matrix of order $n$. This term is
  a model, not a proven bound.
- **Agreement level.** Separately from the pass/fail result, every
  difference is given in units of $2\varepsilon_{53} = 2^{-52}$ times its
  scale (elementwise, the largest element of the array). It is called
  rounding level if at most 100; this constant was fixed before the
  elementwise comparison was first run. A result between the rounding
  level and the a-priori bound is recorded as unexplained.
- **Sensitivity.** A single wrong element (with its symmetry partners) in
  MahoQC's arrays makes the comparison fail from about $2b$, at any
  position, including elements that vanish by symmetry. For these cases
  that is $5 \times 10^{-14}$ to $10^{-12}$ for $S$, $2 \times 10^{-12}$ to
  $2 \times 10^{-11}$ for $T$, $7 \times 10^{-12}$ to $5 \times 10^{-10}$ for
  $V$, and $7 \times 10^{-13}$ to $5.5 \times 10^{-9}$ for the repulsion
  integrals. Such an error leaves the rounding level from about
  $10^{-14}$ to $1.5 \times 10^{-12}$. A sign change or an exchange of two
  functions in one array alone, and an antisymmetric error, are detected.
- **Invariances that remain.** The comparison cannot see an error that
  both programs share by construction: the coordinates and the basis data
  are the same inputs for both, and a shell sign that $S$ and $T$ do not
  determine (one shell on a single atom) is taken from the calibration.
  The generalized eigenvalues and spectra alone do not see a change of
  basis within the same span; the elementwise comparison does.
- **Result.** No check disagrees: 448 checks over 9 cases and both
  function kinds. MahoQC's arrays are exactly symmetric. All but one result
  are at rounding level. Elementwise, the largest levels are 15 ($S$), 13
  ($T$), 38 ($V$), and 128 (repulsion integrals), all at most 0.085 of the
  a-priori bound. The one unexplained result is the elementwise repulsion
  comparison of `integrals-h-inline-l6`: $1.4 \times 10^{-14}$ at an element
  of value $0.42$ (level 128, a-priori bound $5.4 \times 10^{-9}$). It
  lies within MahoQC's a-priori bound for $\ell = 6$ and has not been
  investigated further. `integrals-znh-sto3g` (zinc) agrees at rounding
  level in every check.
- **Independent oracle.** For the $s$-only cases the tool can compare both
  programs with the exact $s$-type oracle of
  [Independent oracles](#independent-oracles) (`--oracle-check`). For
  `integrals-h2-sto3g` MahoQC is within 11 ulp of it for every element
  (2 ulp for $V$). PySCF is up to 70 ulp away for $V$ and 53 ulp for the
  repulsion integrals, so in this case most of the difference between the
  programs lies on PySCF's side.
- **PySCF's basis library.** Not used for the comparison. As an additional
  check, the generalized eigenvalues were also computed with PySCF's own
  STO-3G, 6-31G, and cc-pVDZ. STO-3G and 6-31G differ by up to
  $8 \times 10^{-6}$, from the fewer digits of PySCF's data. PySCF's cc-pVDZ
  is the same space with a different contraction: its user guide states
  that its cc-pV$n$Z data were taken from the Basis Set Exchange
  ([Pritchard et al. 2019](../references/bibliography.md#pritchard-2019))
  with the "optimize general contractions" option. The Basis Set Exchange
  paper cites for that option the reduced form of
  [Hashimoto, Hirao, and Tatewaki (1995)](../references/bibliography.md#hashimoto-1995),
  who state that dropping the uncontracted outermost primitives from the
  contracted functions leaves the space spanned unchanged.
  The generalized eigenvalues agree to $4 \times 10^{-14}$ for $(T, S)$
  and $2 \times 10^{-12}$ for the others, which confirms the same span
  independently of the contraction.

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
| `integrals-h-inline-l6` | `h.xyz` | inline $\ell = 6$, one primitive (amended), spherical | –, 13 | binary64, binary128 |
| `integrals-zn2-sto3g` | `zn2.xyz` | `sto-3g`, spherical | –, 36 | binary32 (expected error only) |
| `integrals-znh-sto3g` | `znh.xyz` | `sto-3g`, both | 20, 19 | binary64, binary32 |

Every array quantity is compared element by element with an absolute
tolerance per scalar type, the bound of [Tolerances](#tolerances) for the
largest element of the case, rounded up to two digits; the comparison
specification states this in its justification, as the M1 cases do. The
largest element is the element of the array with the largest absolute value
$|I|$ in a binary64 run (choice made in implementation, M2 part C). It is not
necessarily the element with the largest bound: an element with heavier
cancellation, whose absolute companion $\bar I$ is large compared with $|I|$,
could in principle have a larger bound. As a check of the choice, the review
of part C (2026-12-10) compared the binary32 self references of the 6-31G,
STO-3G, inline-$d$, cc-pVDZ, and inline-$f$ cases with the binary128 (or,
where there is none, binary64) references of the same case: the largest
difference was 0.037 of the binary32 tolerance. The
counts and the shell list of `results.basis` are compared exactly. The
analytic values of `integrals-h-s-analytic` are also checked against the
closed forms of [Invariants](#invariants) by the module tests. Cases that need
imported data (`sto-3g`, `6-31g`, `cc-pvdz`) are added after the data is
committed.

Amended in implementation (M2 part C), approved by the owner on 2026-12-10: the case
`integrals-h-inline-l6` has one primitive in place of two. With two
primitives its runs took 181 s (binary64) and 239 s (binary128) in the Debug
builds with sanitizers on 2026-12-10, beyond the test run time of
[`README.md`](README.md#test-run-time) (each test about 30 s); with one, in
the full runs of `ctest -j8` on 2026-12-10, they took 26.8 s (binary64,
Debug build with sanitizers and two types), 25.5 s (binary64) and 34.5 s
(binary128, Debug build with sanitizers and four types), and 4.5 s and 10.6 s
in the Release build with four types. The binary128 run of 34.5 s is above
the limit of about 30 s under the load of `-j8`; run alone it took 23.8 s. The $\ell = 6$ contraction of two primitives stays covered by
the module tests ([Contracted and solid-harmonic integrals](#contracted-and-solid-harmonic-integrals)).
"The bound for the largest element of the case" is computed for that one
element (located in the output of a binary64 run, whose value is not used)
by the bound evaluator, with every input taken as carrying a relative error of
$2\varepsilon_p$, because the inputs of the cases are decimal numbers and
coordinates in angstrom, not the dyadic inputs of the test data (clarified in
implementation, M2 part C;
[`integrals-regression-cases.py`](../../tools/reference/integrals-regression-cases.py)).

**Refusal in binary32 of heavy-atom basis sets** (owner decision of
2026-12-10, option 1; [`integrals.md`](../design/integrals.md#range-of-the-scalar-type),
"Range"). At least one case runs a molecule with heavy atoms in one of the
imported basis sets (STO-3G, 6-31G, cc-pVDZ, 6-31G\*) and expects, in
binary32, an error document with `status` `error`, kind
`numerical_failure`, and `prefactor cofactor` named in the message, and in
binary64 a success document with self references. The molecule, the basis
set, and the distance are chosen after the data is imported, so that the
bound evaluator ([`integral_bounds.py`](../../tools/reference/integral_bounds.py))
predicts the refusal in binary32 at `prefactor cofactor` and acceptance in
binary64 for the shells of the case; the prediction and the shells
responsible are recorded in the case README. Such a case needs the extension
of the regression harness by expected error documents, which is designed in
[`regression-harness.md`](../design/regression-harness.md) before it is
implemented ([`basis.md`](../design/basis.md#changes-to-other-documents)).
Until then the refusal is checked by a test of the executable with the same
input ([Range checks](#range-checks)).
(Amended 2026-12-10: the extension was designed and implemented in one step
and approved by the owner on 2026-12-10
([Expected errors](../design/regression-harness.md#expected-errors)). The
refused molecule and its binary64 success are not one case: the case
`integrals-zn2-sto3g` expects the binary32 error only, its binary64 success
stays the long test `mahoqc-integrals-heavy-atom-binary64` (the full check),
and binary64 of a heavy atom runs in the default tests in the separate case
`integrals-znh-sto3g`, which binary32 accepts (owner decision of 2026-12-10;
[Heavy-atom regression case](#heavy-atom-regression-case)). The prediction
and the shells responsible are recorded in the
[README of the fixture](../../tests/fixtures/heavy-atom/README.md), because a
case directory holds no README.)

Status (M2 part C, 2026-12-10, superseded below): the extension of the
harness was not designed, so there was no such regression case; the input
chosen after the import is two zinc atoms 4.5 bohr apart in STO-3G
([`zn2-sto3g.json`](../../tests/fixtures/heavy-atom/zn2-sto3g.json), with its
[README](../../tests/fixtures/heavy-atom/README.md) recording the prediction
of the bound evaluator and the shells responsible).

<a id="heavy-atom-regression-case"></a>
Status (2026-12-10, harness extension): the harness accepts expected error
documents ([Expected errors](../design/regression-harness.md#expected-errors),
approved by the owner on 2026-12-10). The case `integrals-zn2-sto3g` runs the same geometry, written in
angstrom ([`zn2.xyz`](../../regressions/molecules/zn2.xyz): 2.381297447448
angstrom, 4.5 times the CODATA 2022 bohr radius), and expects in binary32 an
error document of kind `numerical_failure` at location `basis.name` whose
message contains `leave the range of binary32 at prefactor cofactor`; the run
gives `The integrals of shells 10, 2 leave the range of binary32 at prefactor
cofactor; use a wider type`, as for the fixture. The refusal has a margin in
the distance: in binary32 two zinc atoms in STO-3G were accepted at 3.5, 4.0,
4.2, and 4.3 bohr and refused at 4.4, 4.45, 4.5, and 5.0 bohr (2026-12-10), so
the rounding of the angstrom coordinate does not decide the outcome. The
prediction and the shells responsible are recorded in the README of the
fixture and referred to from the case's justification and from
[`regressions/M000002/README.md`](../../regressions/M000002/README.md) (a case
directory holds no README).

The case lists binary32 only, as an expected error, and has no self
reference. Its binary64 success is not part of the case, because no refused
input found fits a default test: the binary64 run of this input writes 13 MB
of repulsion integrals (36 functions), beyond the reference size of about
5 MB per case, and took about 90 s in the Debug build with sanitizers, beyond
the test run time of [`README.md`](README.md#test-run-time) (each test about
30 s). No smaller refused input at an ordinary distance fits either. A search
on 2026-12-10 in binary32 with STO-3G and solid-harmonic functions found:

- no refusal for the homonuclear pairs Na to Ca at 3.0, 4.5, 6.0, 7.0, and
  8.0 bohr, nor for Sc, Ti, V, Cr, and Mn at 3.0, 4.5, and 6.0 bohr; Fe, Co,
  Ni, and Cu are accepted at 3.0 and 4.5 bohr and refused at 6.0 bohr, zinc
  is accepted at 3.0 bohr and refused from 4.5 bohr, and Ga, Ge, Se, and Br
  are refused from 4.5 bohr (all with 36 functions; V, Mn, and Co and the
  3.0 and 4.5 bohr results of Fe, Ni, and Cu were added in the review round
  of 2026-12-10), so at 4.5 bohr two zinc atoms are the lightest refused
  homonuclear pair;
- for zinc and krypton with H, He, Li, C, O, Ne, Na, Si, Ar, K, and Ca at
  4.5, 6.0, 8.0, and 10 bohr, refusals only for zinc with Ar (10 bohr), K,
  and Ca (8 and 10 bohr), and krypton with Si, Ar, K, and Ca (8 and 10 bohr;
  krypton and argon also at 7.0 to 7.75 bohr, not at 6.0), with 27 to 31
  functions;
- krypton with Ne refused at 12 bohr and with O at 14 bohr (23 functions), at
  distances far from any bond.

The smallest refused input at an ordinary distance is krypton and argon at
4.0 angstrom (7.56 bohr, about the van der Waals distance; 27 functions,
4.3 MB of repulsion integrals). binary32 refuses it at `prefactor cofactor`
(shells 10, 2), and binary64 accepts it; its binary64 run took 103 s in the
Debug build with sanitizers and 5.2 s in the GCC Release build. Krypton and
neon 12 bohr apart (23 functions, 2.2 MB) took 58 s in the Debug build with
sanitizers. These times were measured one run at a time on a host whose load
average was 20 to 23 on 6 processors from unrelated work, so they are upper
values; a run of krypton and argon in the Debug build that stopped at the
writing of its side-car files, after the integrals, had taken 51 s. Each is
beyond the limit of about 30 s. The
binary64 success therefore stays the long test
`mahoqc-integrals-heavy-atom-binary64`, on the fixture input (4.5 bohr given in
bohr), the full check of binary64 for this input; binary64 of a heavy atom in
the default tests is the case `integrals-znh-sto3g`
([below](#heavy-atom-binary64-case)). The binary32 refusal is also kept in `mahoqc-integrals-executable` and
its hostile-environment twin: they are not redundant with the case, because
they check the whole message (including the shells 10, 2), the data-file
record of the error document, and, in the twin, the independence of the
refusal from the environment, which the harness does not run; they take about
0.3 s.

<a id="heavy-atom-binary64-case"></a>
**binary64 of a heavy atom in the default tests** (owner decision of
2026-12-10: binary64 of a heavy atom also runs in the default tests; the
Zn2 long test stays the full check). The case `integrals-znh-sto3g` runs
zinc hydride in STO-3G ([`znh.xyz`](../../regressions/molecules/znh.xyz):
zinc at the origin, hydrogen at 1.6 angstrom on the $z$ axis, a constructed
geometry), Cartesian and solid-harmonic functions (20 and 19), and lists
binary64 and binary32 as success types with self references. ZnH was chosen
over a single zinc atom because it adds the two-centre integrals of a heavy
atom with a light one at a bonding distance, at nearly the same cost (in the
Debug build with sanitizers the program took 11.8 s of processor time for
ZnH and 9.3 s for Zn, solid-harmonic functions, binary64). binary32 accepts
it, with a margin in the distance: binary32 runs of ZnH in STO-3G at 1.0,
1.2, 1.4, 1.5, 1.6, 1.7, 1.8, 2.0, 2.4, and 3.0 angstrom all succeeded
(2026-12-10), as the search above leads one to expect (no refusal of zinc
with hydrogen at 4.5 to 10 bohr). Its tolerances are those of
[Regression cases](#regression-cases-and-samples), computed by
[`integrals-regression-cases.py`](../../tools/reference/integrals-regression-cases.py).
As a check of the binary32 tolerances, as in the review of part C, the
binary32 self reference differs from the binary64 one by at most 0.020 of the
binary32 tolerance in every array (largest in the overlap; a spot check in
binary64 arithmetic, 2026-12-10).

The choice of types and kinds follows the two budgets of
[`README.md`](README.md#test-run-time) (each test about 30 s in the Debug
build with sanitizers; about 5 MB of references per case). The references
of binary64 and binary32 with both kinds take 3.6 MB. binary128 is not
listed: with solid-harmonic functions only and binary64, binary32, and
binary128, the run of `run-regression` for binary128 took 29.2 s of processor
time (68 s of wall time, load average about 19 on 6 processors) in the Debug
build with sanitizers, at the limit of about 30 s, and the binary128
references alone would take 2.1 MB (4.6 MB with both kinds). With the chosen
set, the runs of `run-regression --case integrals-znh-sto3g` in the Debug
build with sanitizers (GCC, binary128 and `mpfr` enabled) took 16.6 s
(binary64) and 15.7 s (binary32) of processor time, program and comparison
together, and 41 s and 37 s of wall time under a load average of about 18 to
20 on 6 processors from unrelated work (2026-12-10). Both processes are
single-threaded, so the processor time estimates the time on an idle host,
which is within the limit; the wall times under that load exceed it, as do
those of other default tests under the same load. In the full runs of
`ctest -j8` on 2026-12-10 (1-minute load average 20 to 26) its tests took
48.4 s and 44.6 s (binary64, binary32) in the Debug build with sanitizers and
four types and 51.9 s and 49.6 s with two types, next to 52.1 s and 46.2 s for
the binary64 tests of `integrals-h-inline-l6` and `integrals-water-ccpvdz`
in the same run, which took 25.5 s and 24.2 s in part C. These wall times
under load are not the measure of the speed label; that is the CPU time
([Speed labels](#speed-labels) below). In the GCC Release build the program took 0.5 s
(binary64), and the run of `run-regression` 4.7 s of processor time for each
type (14.4 s and 15.8 s of wall time under a load average of about 24); the
case is labelled `fast`, which the measurement under the rule of
[Measuring the speed](../design/regression-harness.md#measuring-the-speed)
(CPU time, owner change of 2026-12-10) confirmed: 5.53 s (binary64) and
4.61 s (binary32) of CPU time ([Speed labels](#speed-labels)).

The self references of `integrals-znh-sto3g` were generated with
`update-reference` from the clean reference build of part C (GCC Release,
binary128 and `mpfr` with MPLAPACK f1575f6, of a clean checkout of
`d0177dacf2ebf083def458e57f716bdbba16621c`), as
[Updating references](../design/regression-harness.md#updating-references)
requires; their `provenance.source_revision` is that commit, without a
suffix. No file that affects the executable changed between that commit and
the tree the references were added to: `git diff d0177da HEAD` over
`modules/`, `apps/`, `cmake/`, `CMakeLists.txt`, and `CMakePresets.json`
changes only `apps/integrals/CMakeLists.txt` (the registration of tests of
the executable) and the test script of the executable, and the working tree
changes only `cmake/MahoqcRegression.cmake` (the registration of regression
tests); the basis-set data under `modules/basis/data/` did not change.
Generated a second time from the same build, the references were identical
byte for byte.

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
the integrals and `mahoqc-integrals` are part B
([below](#implementation-record-part-b)). The tests of part A pass (2026-12-09) in the configurations listed in the
[record of `basis`](basis.md#implementation-record):

| Test (CTest name) | File | Plan items |
| --- | --- | --- |
| `symbolic-boys` | [`verify_boys.py`](../../tools/symbolic/verify_boys.py) | [Mathematical correctness](#mathematical-correctness): `BOY-TR-001` to `BOY-TR-005`; the inequalities numerically, reported as such |
| `integrals-boys` | [`test_boys.cpp`](../../modules/integrals/tests/test_boys.cpp) | [Boys function references](#boys-function-references): values, expected outcome of the range check, loop bound and term counts, measurement of `exp`, properties; the thresholds and the defects; on the representative grid |
| `integrals-boys-full-grid-references`, `integrals-boys-full-grid` (long checks) | [`boys-test-values.py`](../../tools/reference/boys-test-values.py), [`test_boys.cpp`](../../modules/integrals/tests/test_boys.cpp) | The same, on the full grid of the plan |

`integrals-boys` also runs in the hostile environment. Its references are in
the text data file
[`boys-references.txt`](../../modules/integrals/tests/data/boys-references.txt),
whose path CMake passes to the test as its first argument, regenerated with
`python3 tools/reference/boys-test-values.py --data > modules/integrals/tests/data/boys-references.txt`.
(Amended for the test run-time decision (2026-12-10): the file holds the
representative grid, 981 points and 1.1 MB, about 7 minutes to generate on six
processors shared with other jobs, in place of the full grid of the plan,
4381 points and 4.9 MB, about 30 to 45 minutes (26 minutes on 2026-12-10, in the
long check); on 2026-12-09 a second generation
had reproduced the full file byte for byte. The full grid is written by
`python3 tools/reference/boys-test-values.py --data --full --output FILE`,
which the long check `integrals-boys-full-grid-references` runs, writing
`boys-references-full-grid.txt` in the build tree, before
`integrals-boys-full-grid` runs `integrals_test_boys` on it. On 2026-12-10
that generation reproduced every point and term line of the full file of
2026-12-09; only the header comment differs. Every point line of the
representative file is identical to the line of the same point in the full
file, and its term lines are those of the full file: the largest term counts
lie at the points that both grids keep.) The format is line-oriented; lines starting with `#` are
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
plan's full grid would multiply the generation time.

**Representative grid** (amended for the test run-time decision,
2026-12-10). The data file of `integrals-boys` keeps, of the grids above:
every per-type point (the switching points $\max(2n_{\max} + 1, w_p)$ with
their neighbours one unit in the last place away, the largest argument in
range per type and top order with its neighbours, and the 16 subnormal
exponentials per IEEE type), $w = 0$, and the largest finite binary32 value.
The regular part is thinned: in `shared`, the logarithmic grid to 2 points per
decade below $10^{-3}$, where the series stops after a few terms, and 10 per
decade from $10^{-3}$ to $10^{6}$; the half-integers up to 64, which contain
every switching point $2n_{\max} + 1 \le 61$ and $w_p = 11, 21, 41$ of the IEEE
types; and every tenth integer from 70 to 400 (305 points in place of 2239).
In `binary32-extension`, 4 points per decade from $10^{6}$ (131 in place of
1302). In `mpfr-grid`, 1 point per 3 decades below $10^{-3}$ and 1 per decade
from $10^{-3}$ to $10^{6}$, every 40th integer up to 400, every 8th integer
from 40 to 120, and the integers and half-integers from 88 to 94 around the
switching point 91 (50 points in place of 345). The tables `binary32`,
`binary64`, `binary128`, and `mpfr` are unchanged. The largest term counts
for $n_{\max} \le 24$ are still those of the design ("Cost"): $k_e$ 73, 93,
142, 321 and $J$ 24, 24, 44, 85 for binary32, binary64, binary128, and `mpfr`
at 256 bits; and every IEEE type still has its 16 subnormal results of
$\exp(-w)$. The comparison with the
references runs only at 256 bits, the precision of CTest; at another `mpfr`
precision the test reports that it is skipped. The measurement of `exp`
against MPFR, on the same arguments as the values and including at least 16
subnormal results per IEEE type, runs only in builds with `mpfr`.

<a id="implementation-record-part-b"></a>
### Part B: the integrals and `mahoqc-integrals`

Part B provides the integrals
([`integrals.hpp`](../../modules/integrals/include/mahoqc/integrals/integrals.hpp),
[`range.hpp`](../../modules/integrals/include/mahoqc/integrals/range.hpp),
[`mcmurchie_davidson.hpp`](../../modules/integrals/src/mcmurchie_davidson.hpp))
and the executable [`mahoqc-integrals`](../../apps/integrals/main.cpp). Its
tests pass (2026-12-10) in four configurations: GCC Debug with ASan and
UBSan (binary32, binary64), Clang Release (binary32, binary64), and GCC Debug
with ASan and UBSan and GCC Release, both with binary128 and `mpfr` (MPLAPACK
f1575f6). Every test also runs in the [hostile environment](README.md#hostile-environment),
the reference tests on a subset (below).

| Test (CTest name) | File | Plan items |
| --- | --- | --- |
| `integrals-primitive` | [`test_primitive.cpp`](../../modules/integrals/tests/test_primitive.cpp) | [Primitive integrals](#primitive-integrals): all four items; the accepted values of [Range checks](#range-checks) against oracle 3; the eight orders of a primitive quartet ([Invariants](#invariants)), as separate references |
| `integrals-range` | [`test_range.cpp`](../../modules/integrals/tests/test_range.cpp) | [Range checks](#range-checks): the rule itself, every refusal of the plan with its quantity, a refusal at every check that can be the first to refuse (primitive and contraction cases), the final checks of `compute_integrals` with their messages, exact zeros and cancellations, the location and message of a refused block, $K^4$ beyond `Index` |
| `integrals-contracted` | [`test_contracted.cpp`](../../modules/integrals/tests/test_contracted.cpp) | [Contracted and solid-harmonic integrals](#contracted-and-solid-harmonic-integrals); translation and rotation ([Invariants](#invariants)); the self-overlap of contracted functions ([`basis.md`](basis.md#normalization)) |
| `integrals-invariants` | [`test_invariants.cpp`](../../modules/integrals/tests/test_invariants.cpp) | [Invariants](#invariants): positions of the copying, NaN fill, `compute_integrals` on a water-like basis with a $d$ shell on the oxygen atom and a $p$ and an $s$ shell on the hydrogen atoms against references, symmetry, unit diagonal, the permutation for $\ell \le 1$, definiteness, Cauchy–Schwarz, the analytic special cases |
| `mahoqc-integrals-executable` | [`test_mahoqc_integrals.py`](../../apps/integrals/tests/test_mahoqc_integrals.py) | The [executable](../design/integrals.md#the-executable-mahoqc-integrals): document, thresholds, units, side-car files, kinds, errors, and one input of each refused kind in binary32 ([Range checks](#range-checks)) |
| `symbolic-hermite` | [`verify_hermite.py`](../../tools/symbolic/verify_hermite.py) | [Mathematical correctness](#mathematical-correctness): `GPT-TR-001`, `HER-TR-001` to `HER-TR-003` (exact) |
| `symbolic-integrals` | [`verify_integrals.py`](../../tools/symbolic/verify_integrals.py) | [Mathematical correctness](#mathematical-correctness): `OVL-TR-001`, `KIN-TR-001`, `HER-TR-004`, `HER-TR-005`, `NAI-TR-001`, `ERI-TR-001`, `ERI-TR-003` (exact, with three numerical checks reported as such); the analytic special cases of [Invariants](#invariants) |

**References.** The generator
[`integrals-test-values.py`](../../tools/reference/integrals-test-values.py)
takes every value from oracle 3 with its double-evaluation check,
cross-checks oracle 3 against oracle 1 (one-electron integrals for
$\ell \le 3$, $s$ nuclear attraction) and oracle 2 (sampled repulsion
integrals) and stops on a disagreement (972 cross-checks), and forms
contraction, normalization, and the solid-harmonic transformation with the
functions of [`basis-test-values.py`](../../tools/reference/basis-test-values.py).
The bound data of every value (absolute companion $\bar I$, rounding count,
input and Boys coefficients) and the expected outcome of the range checks per
type come from the bound evaluator
[`integral_bounds.py`](../../tools/reference/integral_bounds.py), which
applies the evaluation order of the design to absolute values and is used
for tolerances only; the outcome of a contracted block is evaluated over all
its elements, also where only a sample is written. Where the outcome of a
value or block is not "accepted" for a type, the data also list the
quantities whose checks the bound evaluator finds refused or undecided, and
each file ends with the numbers of values (blocks) expected accepted,
refused, and either per type (after the review of part B). There are two
text data files, whose format is described in the generator:
[`integrals-primitive-references.txt`](../../modules/integrals/tests/data/integrals-primitive-references.txt)
(0.44 MB; 303 one-electron groups and 176 repulsion groups with 3 998 IEEE
values, 30 groups with 180 `mpfr` values) and
[`integrals-contracted-references.txt`](../../modules/integrals/tests/data/integrals-contracted-references.txt)
(0.74 MB; 100 IEEE blocks with 8 428 elements and 7 `mpfr` blocks with 133
elements, Cartesian and solid-harmonic). They are regenerated with
`python3 tools/reference/integrals-test-values.py --data modules/integrals/tests/data`
(14 minutes with six processes on 2026-12-10, on a machine shared with
other jobs, load average 7 to 12 on six processors). The cases added after
the review draw their samples from a second random generator, so that the
samples of the other cases are those of the first generation. The IEEE values are computed at 100
digits and written with 40; the `mpfr` values (256 bits only) are computed
at 160 digits and written with 100.

The cases (owner decision of 2026-12-09 on the test run time: representative
cases, not exhaustive grids; random samples with a fixed seed):

- one-electron primitive integrals: every pair $\ell_a, \ell_b \le 6$ at the
  three geometries and two exponent pairs of the plan, all component pairs
  where a pair has at most 9, otherwise 3 sampled; the nucleus at the product
  center for $(\ell_a, \ell_b) = (0, 0), (1, 1), (3, 2), (6, 6)$; the
  cancellation $\tilde E^{11}_0 = 0$ for $(1, 1), (2, 1), (3, 3)$ with every
  component pair in which it occurs; the one-electron range cases;
- repulsion: every canonical quartet type with
  $\ell_a + \ell_b + \ell_c + \ell_d \le 8$ at the four-center geometry (all
  components up to 16, otherwise 6 sampled; one integral of each against
  oracle 2); $(\ell 0|\ell 0)$ and $(\ell \ell|\ell \ell)$ for
  $\ell = 4, 5, 6$ on one, two, and four centers (8 sampled components each,
  3 against oracle 2); $(\ell 0|\ell 0)$ with exponents $10^{4}$ and 0.05 in
  the four orders within each pair, $\ell = 4, 5, 6$, two and four centers
  (4 sampled each, 1 against oracle 2), and the four combinations of a tight
  pair (both $10^{4}$) and a diffuse pair (both 0.05) in the bra and the ket,
  on two and four centers (4 sampled each, 1 against oracle 2; added after
  the review); the eight orders of two primitive quartets (12 and 6 sampled
  components); the repulsion range cases, among them $\vartheta \approx 0.01$
  (refused at `Hermite Coulomb integral` in binary32);
- contracted blocks (computed whole by the test; the file holds all elements
  up to 9 per two-index block and 16 per quartet, otherwise 4 and 8 sampled
  Cartesian and as many solid-harmonic ones): every pair
  $\ell_a, \ell_b \le 6$ of shells of three primitives; the self-overlap of
  one shell of three primitives for each $\ell \le 6$ with the diagonal of
  both kinds; the quartet $(d p|p s)$ of three and of two primitives; five
  quartets up to $\ell = 6$ of two primitives; the translated and rotated
  copies of the blocks $(p s)$, $(d p)$, $(f p)$ and of the two-primitive
  $(d p|p s)$ with all their Cartesian elements; the whole bases with all
  elements;
- `mpfr` at 256 bits: one-electron pairs $(0, 0)$, $(1, 0)$, $(2, 1)$,
  $(3, 3)$, $(5, 2)$, $(6, 6)$ at two exponent pairs and one on one center;
  repulsion quartets with $\ell \le 2$ and $\ell_a + \ell_b + \ell_c + \ell_d \le 4$,
  and four with $\ell = 6$, two of them with widely different exponents;
  contracted blocks $(s s)$, $(f p)$, $(i s)$, self-overlaps for
  $\ell = 0, 3$, and two quartets.

The hostile-environment runs of `integrals-primitive` and
`integrals-contracted` compare every 10th group or block of each table
(`--every 10`), and that of `integrals-invariants` leaves out the water-like
basis and keeps the positions and the analytic cases (with
`compute_integrals` in every type): they test the independence of the
numerical context from the environment, not the accuracy, which the plain
runs test on all references.

**Tolerances.** The bound of [Tolerances](#tolerances), with
$\varepsilon_{\mathrm{in}}$ and the Boys term from the bound data and the
Boys constant of each type from the design's table, plus a factor
$1/(1 - b)$ for the terms of higher order and $2\varepsilon_p \lvert I \rvert$
for the rounding of the reference and of the difference
([`reference_support.hpp`](../../modules/integrals/tests/reference_support.hpp)).
Each value carries one outcome character per type: accepted, refused, or
either (when the evaluation lies within its error bound of a threshold of the
rule). A refusal where acceptance is expected, or the reverse, fails, and a
refusal must name one of the quantities listed for the value. The numbers of
expected outcomes are compared with those of the data: for the primitive
values 2 612 accepted, 104 refused, and 1 282 either in binary32, 3 864 and
134 either in binary64, and all accepted in binary128 and `mpfr`; for the
contracted blocks 33 and 67 either in binary32, 45 and 55 either in
binary64. MahoQC refuses the 104 values as expected and accepts every
"either" value in every type.

**Measured errors.** (Clarified in implementation, M2 part B: the errors are
measured against the oracle-3 references, computed at 100 digits for the
IEEE types and at 160 digits for `mpfr` at 256 bits, rather than against
MahoQC's own `mpfr` at 512 bits; the references are independent of the
McMurchie–Davidson route and at least as accurate. The regression molecules
are part C; measured against `mpfr` at 512 bits on 2026-12-10, as planned:
[Record: regression cases](#precision-record-2026-12-10).) Over the primitive, contracted, and whole-basis values of each
type (the same in all four builds that have the type):

| Type | Values | Largest $\lvert \hat I - I \rvert / \bar I$ | Largest error / tolerance | Largest $\lvert \hat I - I \rvert / \lvert I \rvert$, $\lvert I \rvert \ge 10^{-3} \bar I$ |
| --- | --- | --- | --- | --- |
| binary32 | 18 426 | $7.9\,\varepsilon_p$ (primitive overlap) | 0.144 (primitive overlap) | $2.1 \times 10^{-5}$ (contracted repulsion, solid-harmonic) |
| binary64 | 18 530 | $16.2\,\varepsilon_p$ (primitive repulsion) | 0.117 (primitive overlap) | $2.6 \times 10^{-14}$ (primitive repulsion) |
| binary128 | 18 530 | $8.2\,\varepsilon_p$ (primitive repulsion) | 0.068 (primitive overlap) | $2.3 \times 10^{-32}$ (primitive repulsion) |
| `mpfr` (256 bits) | 313 | $12.1\,\varepsilon_p$ (primitive repulsion) | 0.060 (primitive overlap) | $9.5 \times 10^{-76}$ (contracted overlap, solid-harmonic) |

Every error is within its bound; the largest ratio to the tolerance is
0.144. The ratio $\bar I / \lvert I \rvert$ reaches $10^{8}$ for primitive and
$10^{9}$ for contracted nuclear-attraction integrals and $10^{22}$ for
primitive repulsion integrals that are small by symmetry (beyond that only
elements that vanish in exact arithmetic, whose references are nonzero at the
level of the oracle precision, such as off-diagonal self-overlaps); the tests
print the distributions by decade. The binary32 accuracy criterion is the
proved bound (owner decision of 2026-12-10;
[open question 4](../notes/integrals/m2-integrals-notes.md#open-questions)):
the largest measured error/bound ratio, 0.144, meets it.

**Range checks: every check** (after the review of part B). A mutation
harness in a scratch copy of the module (not part of the repository) removes
one range check of
[`mcmurchie_davidson.hpp`](../../modules/integrals/src/mcmurchie_davidson.hpp)
at a time, together with the throws of the Boys values, the cofactor
limit, the finiteness of the contracted and solid-harmonic blocks, and the
NaN check (63 checks in all), and runs the tests of part B. The cases of
`integrals-range` were found with it, partly by a search over random
primitive inputs that records which check refuses. Each of 47 checks is the
first to refuse in some case of `integrals-range`, so removing it fails that
test. Removing all checks of one quantity name (pair quantity, Hermite
coefficient, Boys argument, Boys function, power of 2 varpi, Hermite Coulomb
integral, primitive integral, prefactor cofactor, contracted integral) or the
NaN check also fails it. The other 16 checks cannot be the first to refuse
for any input, so removing one of them alone leaves the outcome unchanged:

- $\zeta$ (two terms) and $\xi_a \xi_b/\zeta$: when either is refused, the
  product $\xi_a \xi_b$ or one of $\xi_a/\zeta$, $\xi_b/\zeta$ is refused
  at the same quantity name (the reduced exponent is $\xi_a (\xi_b/\zeta)$);
- $X_{ab}$: below $2 t_{\min}$ with a coordinate below $t_{\min}$, one of
  $X_{Pa}$, $X_{Pb}$ or $P$ is then refused (their factors $\xi_b/\zeta$
  and $\xi_a/\zeta$ add up to 1), and an overflow is refused at $X_{Pa}$;
- $2\zeta$, $\pi/\zeta$, $\sqrt{\pi/\zeta}$, $2\pi/\zeta$, $2\varpi$,
  $2(2b+1)\xi_b$, $\zeta + \eta$, and $\sqrt{\zeta + \eta}$:
  in range whenever the checks before them pass ($\zeta \ge 2 t_{\min}$,
  and $\zeta \ge 2^{127}$ in binary32 is refused at $\xi_a \xi_b$ or
  $\xi_b/\zeta$);
- $4\xi_b^2$: it overflows only for $\xi_b > 2^{63}$ in binary32, where the
  kinetic energy's $\tilde E^{0,b+2}_{b+2} = (2\zeta)^{-(b+2)}$ is refused
  first;
- the sum of the three products of the kinetic energy: its terms are
  checked one by one, so it can fail only by overflow, which the following
  product with $1/2$ also refuses;
- $\zeta\eta$, $\vartheta$, and $\zeta\eta\sqrt{\zeta+\eta}$: each refusal of
  one implies one of the next, at the same name (an overflow of $\zeta\eta$
  makes $\vartheta$ infinite; a denominator below $t_{\min}$ makes the
  constant $2\pi^{5/2}/(\zeta\eta\sqrt{\zeta + \eta})$ overflow).

These are redundant within the rule, not untested values: each such
quantity is checked, and an input that would make it fail is refused with the
same quantity name by a neighbouring check. The finiteness check of the
solid-harmonic blocks of `compute_integrals` cannot be reached through a
normalized basis in binary32, whose exponents the basis module limits; it is
tested directly (`detail::finite_spherical_block`), as is the NaN check
(`detail::check_repulsion_written`).

**Symbolic verification.** `verify_hermite.py` (752 checks) and
`verify_integrals.py` (751 checks, three of them numerical with `mpmath` at
30 or 50 digits) are registered as `symbolic-hermite` and
`symbolic-integrals` and pass; each takes 12 to 15 s alone on the shared
machine. Where the records of the derivations describe a check more
narrowly, the programs follow them, with these differences:
`OVL-TR-001` and `KIN-TR-001` integrate exactly through the moment
generating function $\int \exp(-\alpha x^2 + \beta x)\,\mathrm{d}x$, itself
integrated by SymPy, rather than by `sympy.integrate` on each product, which
takes minutes; `HER-TR-005` differentiates in a polynomial form in which
$\mathrm{d}F_k/\mathrm{d}w = -F_{k+1}$ is applied as the chain rule, checked
against SymPy's differentiation of the undefined function up to
$t + u + v = 4$; `HER-TR-002` uses $\Xi^{x}_{ab} = 1$ in rational arithmetic
(both sides are linear and homogeneous in it) and a symbolic $\Xi^{x}_{ab}$
for $a_x, b_x \le 2$; `ERI-TR-001` compares
[`ERI-EQ-103`](../derivations/integrals/electron-repulsion.md#eri-eq-103)
with Boys (1950), Eq. (26), without its exponential prefactor, with Boys's
$F$ of his Eq. (16).

**Run times** (2026-12-10, plain `ctest -j8` after reconfiguring, on a
six-processor machine shared with other jobs, load average about 10 to 13):
the default suite has 107 tests in the builds with two types and 132 with
four, and takes 68 s (GCC Debug with sanitizers, binary32 and binary64), 48 s
(Clang Release), 183 s (GCC Debug with sanitizers, four types), and 52 s (GCC
Release, four types). The slowest tests of part B are
`integrals-contracted` (16 s, 0.6 s, 33 s, 4 s in these builds),
`integrals-invariants` (4 s, 0.4 s, 31 s, 4 s), and `symbolic-integrals`
(21 to 29 s); run alone, `integrals-contracted` and `integrals-invariants`
take 15 to 16 s in the four-type Debug build and the symbolic programs 9 and
11 s. The tests above about 30 s in that build predate part B
(`system-binary32_adequacy`, `integrals-boys`, `symbolic-boys`,
`regression-tools-tests`, `symbolic-system`) and are handled separately
(amended for the test run-time decision (2026-12-10): handled, see
[Test run time](#test-run-time-2026-12-10) below). The
long checks were run once, on 2026-12-10, in the Clang build configured with
`-DMAHOQC_ENABLE_LONG_TESTS=ON`: `integral-oracles-selfcheck` passed in
194 s and `integral-oracles-selfcheck-full` in 1 274 s (21 minutes for
`ctest -L long -j8`, load average 9 to 14). They check the oracles; the
generator also cross-checks the oracles on the values it writes.

<a id="test-run-time-2026-12-10"></a>
### Test run time (2026-12-10)

The five tests above the per-test limit of [`README.md`](README.md#test-run-time)
that predate part B were brought within it on 2026-12-10. Each was profiled
first; the changes, in the order of preference of the owner's decision
(faster with the same checks, then representative cases with the rest as a
long check, then a subset in the hostile environment, which none needed):

- `integrals-boys`: the test converted the 31 decimal references of a point
  to the scalar type once per pair of top order and order, about 500
  conversions per point in place of 31, and evaluated the parts of the
  tolerance that do not depend on the order, and the decimal text of
  $t_{\min}$, again for every order of every call; it also repeated the call
  of top order 30 for the properties. Each is now done once, with the same
  operations in the same order, so that the tolerances are bit-identical: on
  the full grid the test makes the same 292 519 checks and reports the same
  largest error-to-tolerance ratios. The remaining time was the `mpfr` table,
  most of it the test's own tolerance arithmetic at 256 bits; the data file
  now holds the [representative grid](#implementation-record), and the full
  grid is the long check `integrals-boys-full-grid`.
- `system-binary32_adequacy`: four molecules of 1000 atoms took 95 % of the
  time, each about 25 s in `mpfr` at 256 bits in the Debug build with
  sanitizers. The default run takes the 15 molecules of up to 125 atoms; the
  whole series is the long check `system-binary32_adequacy-full-series`
  ([`system.md`](system.md#binary32-adequacy)). The binary32 and binary64
  energies are no longer evaluated twice per molecule (11 checks of the
  rejection beyond the size limit were made twice and are made once).
- `symbolic-boys`: the exact integrals of `BOY-TR-001` for $n \le 3$ use
  SymPy's Meijer G-function method, which gives the same closed forms as the
  default method in 1.4 s in place of 21 s, and is checked to leave no
  unevaluated integral (4 checks added); the exact zero test of
  `BOY-EQ-102` and `BOY-EQ-104` expands the numerator over a common
  denominator, which decides the zero of these rational expressions, in place
  of `simplify`; `BOY-EQ-113` builds the powers $e_{\mathrm{up}}^{2j-2}$ and
  $(j!)^2$ up from $j - 1$; the `gammainc` values, $\exp(\pm w)$, and the text
  of $w$ in the check names are formed once per argument; and the five
  transformations run in three worker processes (CTest reserves three
  processors). The checks are otherwise unchanged; deliberately planted
  errors in `BOY-TR-001` and `BOY-TR-004` were detected.
- `symbolic-system`: the spin matrices of `GEO-TR-005` are multiplied in the
  sparse format of SymPy's `DomainMatrix`, with the same exact
  Gaussian-rational arithmetic, in place of the dense format; planted errors
  in $\hat{\mathcal S}_x$ and in the eigenvalue were detected.
- `regression-tools-tests`: almost all of the time is in about 200
  subprocesses of the tools; the 22 independent groups of the test run in
  four forked worker processes, each in a scratch directory of its own
  (CTest reserves four processors). A planted failure and a planted
  exception in a group are reported.

Run alone, one after the other on the shared machine (load average about 10
to 12), before (the programs of commit `b47bde0`) and after, in seconds; the
hostile-environment run in parentheses:

| Test | GCC Debug, sanitizers, 2 types | Clang Release | GCC Debug, sanitizers, 4 types | GCC Release, 4 types |
| --- | --- | --- | --- | --- |
| `integrals-boys`, before | 10.8 (11.6) | 0.5 (0.5) | 55.1 (66.8) | 4.9 (4.4) |
| `integrals-boys`, after | 0.7 (0.7) | 0.1 (0.1) | 6.4 (5.1) | 0.4 (0.4) |
| `system-binary32_adequacy`, before | 8.0 (9.2) | 0.1 (0.2) | 107.0 (131.5) | 8.0 (7.1) |
| `system-binary32_adequacy`, after | 0.9 (1.2) | 0.0 (0.0) | 3.9 (4.0) | 0.2 (0.2) |

The build-independent tests, before and after: `symbolic-boys` 32.2 s and
5.2 s (11.5 s of processor time), `symbolic-system` 21.9 s and 0.8 s,
`regression-tools-tests` 24.1 s and 10.7 s (about 24 s of processor time
before and after).

In the plain `ctest -j8` after reconfiguring (2026-12-10, load average 10 to
18), in the same four builds, in seconds:

| Test | GCC Debug, sanitizers, 2 types | Clang Release | GCC Debug, sanitizers, 4 types | GCC Release, 4 types |
| --- | --- | --- | --- | --- |
| `integrals-boys` (hostile) | 1.3 (1.0) | 0.1 (0.2) | 12.6 (11.6) | 1.6 (1.4) |
| `system-binary32_adequacy` (hostile) | 1.4 (1.4) | 0.1 (0.0) | 8.6 (9.1) | 0.4 (0.4) |
| `symbolic-boys` | 11.6 | 12.2 | 10.8 | 12.6 |
| `symbolic-system` | 1.3 | 1.8 | 1.2 | 1.4 |
| `regression-tools-tests` | 12.3 | 13.6 | 12.5 | 14.8 |
| Whole suite | 36 | 28 | 64 | 32 |

Before, the slowest of these took 183 s (`system-binary32_adequacy`, four
types, Debug) and the suites 68, 48, 183, and 52 s. The slowest tests are now
those of part B in the four-type Debug build: `integrals-contracted` 35 s,
`mahoqc-integrals-executable` 32 s (31 s in the hostile environment), and
`integrals-invariants` 31 s.

The long checks, run once on 2026-12-10 in the GCC Debug build with
sanitizers and four types configured with `-DMAHOQC_ENABLE_LONG_TESTS=ON`
(`ctest -L long -j8`, 49 minutes, load average 8 to 15), all passed:
`integral-oracles-selfcheck` 145 s, `integral-oracles-selfcheck-full`
1 357 s, `integrals-boys-full-grid-references` 1 566 s,
`integrals-boys-full-grid` 43 s (292 519 checks, as before the change), and
`system-binary32_adequacy-full-series` 186 s (829 checks).

Not yet done: the [black-box comparison](#black-box-comparison), the
regression cases and samples (part C), and the binary32 accuracy criterion
(owner; decided on 2026-12-10: the proved bounds). (Amended for part C: the regression cases and samples are recorded
[below](#implementation-record-part-c). Amended on 2026-12-10: the black-box comparison is recorded
[above](#black-box-comparison).)

<a id="implementation-record-part-c"></a>
### Part C: regression cases and samples

The eight cases of [Regression cases](#regression-cases-and-samples) are in
[`regressions/M000002/`](../../regressions/M000002/README.md), with
`input.json` and `comparison.json` written by
[`integrals-regression-cases.py`](../../tools/reference/integrals-regression-cases.py)
and self references for every listed scalar type (24 references, 0.02 to 4.1 MB
per case, 11.4 MB in all). Every array of `results.cartesian` and
`results.spherical` is compared under the absolute tolerance of the case, and
the two function counts and the members `atom`, `angular_momentum`,
`primitive_count`, `first_cartesian_function`, and `first_spherical_function`
of every shell of `results.basis` exactly; `function_type`, a string, is not
compared by the harness. The binary64 runs are also compared with the
higher-precision self references of the same case, as for M1; all pass.
(Added on 2026-12-10, after the review of M2: with the two cases added after
part C, `integrals-zn2-sto3g`, which expects an error and has no self
reference ([Heavy-atom regression case](#heavy-atom-regression-case)), and
`integrals-znh-sto3g` ([binary64 of a heavy atom](#heavy-atom-binary64-case)),
M2 has 10 cases with 26 self references, 15.0 MB in all.) The
three samples are in [`samples/M000002/`](../../samples/M000002/README.md).

The self references were generated with `update-reference` from a clean
build (GCC Release, binary128 and `mpfr` with MPLAPACK f1575f6) of a clean
checkout of `d0177dacf2ebf083def458e57f716bdbba16621c`, the repository commit
that holds the imported basis-set data and the code of part C; their
`provenance.source_revision` is that commit, without a suffix, and the commit
that adds them changes no file that affects the executable
([Updating references](../design/regression-harness.md#updating-references)).
An earlier set had been generated in the same way from a scratch commit made
outside the repository (`a56ecc581971a8b1ab7f2e519f30438df4a5585d`), whose tree
equals the code and data of d0177da. Every value of the 24 new references was
compared with the earlier set by its exact text, and every side-car file byte
for byte: only `provenance.source_revision` differs; `update-reference`
reported every compared quantity unchanged.

The slowest regression tests in the Debug build with sanitizers and four
types (2026-12-10, `ctest -j8`): `integrals-h-inline-l6` 25.5 s (binary64)
and 34.5 s (binary128; 23.8 s run alone), `integrals-water-ccpvdz` 24.2 s
(binary64) and 21.0 s (binary32), `integrals-h2-inline-f` 18.7 s (binary64)
and 14.0 s (binary32). In the Debug build with sanitizers and two types:
`integrals-h-inline-l6` 26.8 s, `integrals-water-ccpvdz` 24.6 s and 18.8 s,
`integrals-h2-inline-f` 18.4 s and 16.0 s. In the Release builds the same
tests took 4.2 to 10.6 s.

Speed labels (owner decision of 2026-12-10: the 10 s of
[Fast and slow](../design/regression-harness.md#choices-made-in-drafting) are
measured in a Release build, binary128 included). In the GCC Release build
with four types (binary32, binary64, binary128, `mpfr`) under `ctest -j8` on
2026-12-10 the slowest regression tests, in two runs, were
`integrals-h-inline-l6` 10.1 and 8.0 s (binary128), `integrals-water-ccpvdz`
8.8 and 9.9 s (binary64), and `integrals-h2-inline-d` 7.8 and 9.1 s
(binary128). Run one at a time in the same build, the slowest test took
5.2 s (`integrals-h-inline-l6`, binary128), of which the program took 3.0 s
and the comparison the rest. `integrals-h-inline-l6` was labelled `slow`
(owner decision of 2026-12-10), the seven other cases `fast`; superseded by
the [measurement below](#speed-labels).

<a id="speed-labels"></a>
**Speed labels, measured under the rule** (2026-12-10;
[Measuring the speed](../design/regression-harness.md#measuring-the-speed)).
Host: Intel Core i5-9600 (6 processors), GCC 15.2.0, Release build with
binary128 and `mpfr`; the 27 regression tests of M2 one at a time under
`nice -n 19`, three rounds, CPU time of `ctest` and its children; 1-minute
load average 8 to 12 from unrelated work; all 81 runs passed. Largest CPU
times: `integrals-water-ccpvdz` 9.86 s (binary64; runs 6.35, 7.22, 9.86 s)
and 6.73 s (binary32); `integrals-h-inline-l6` 6.59 s (binary128);
`integrals-znh-sto3g` 5.53 s (binary64) and 4.61 s (binary32);
`integrals-h2-inline-d` 5.43 s (binary128); every other test 4.6 s or less.
`integrals-water-ccpvdz` lies in the band near the limit; the owner labelled
it `fast`, and relabelled `integrals-h-inline-l6` `fast` (decisions of
2026-12-10). Every M2 case is `fast`.
