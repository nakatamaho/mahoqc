# Verification of `system`

Status: milestone M1. The plan was written before implementation; it states
how the [`system`](../design/system.md) module and `mahoqc-system` are
verified against the formulation
[`molecular-system.md`](../formulation/system/molecular-system.md). The module,
the executable, and the tests of [Implementation correctness](#implementation-correctness)
exist, and their results are recorded below
([Implementation record](#implementation-record), [Binary32 adequacy](#binary32-adequacy)).
The [black-box comparison](#black-box-comparison), the
[regression cases](#regression-cases), the samples, and the
[harness change](#integer-comparison-in-the-harness) are still planned.

The three questions of [`README.md`](README.md) are kept apart: source fidelity
(the element list and the starting physics were read correctly), mathematical
correctness (the derivations are sound), and implementation correctness (the
code evaluates the formulation), the last against oracles that do not share the
implementation path.

<a id="source-fidelity"></a>
## Source fidelity

| Item | Source | Check |
| --- | --- | --- |
| Element symbols and atomic numbers, [`GEO-DEF-001`](../formulation/system/molecular-system.md#geo-def-001) | [IUPAC periodic table, 4 May 2022](../references/bibliography.md#iupac-periodic-table-2022) | Done, by two independent machine extractions from the PDF whose SHA-256 matches the bibliography entry. (1) Writer, 2026-12-08: the `pdftotext -layout` text paired by column position into 118 symbol and number pairs, which agreed with an independently written list and from which the formulation table was generated ([notes](../notes/system/m1-system-notes.md#reading-of-the-iupac-table)). (2) Reviewer, 2026-12-08: a different script, written without the writer's, paired the number lines with the symbol lines of the same text by token order, with separate handling of the row whose number line contains the legend; its 118 pairs were compared with the 118 symbols of the formulation table: no mismatch, 118 distinct symbols. These two checks are the evidence (owner decision of 2026-12-08); no reading by a person is required |
| $E_{\mathrm h} = e^2/(4\pi\epsilon_0 a_0)$, [`GEO-EQ-104`](../derivations/system/nuclear-repulsion.md#geo-eq-104) | [CODATA 2022](../references/bibliography.md#codata-2022), Tables XXXIII and XXXV | Done while drafting: expression read in both tables |
| Nucleus-nucleus repulsion in atomic units | [Loos (2026)](../references/bibliography.md#loos-2026), Eq. (1.3b) | Done while drafting: agrees with [`GEO-EQ-109`](../derivations/system/nuclear-repulsion.md#geo-eq-109) |
| Multiplicity, $\mathcal M_S$ range, $\mathcal M_S$ of a determinant | Loos (2026), Eqs. (1.238)–(1.241) | Done while drafting, and checked again in review: used as stated in [`electron-counts.md`](../derivations/system/electron-counts.md) |
| $\langle \hat{\mathcal S}^2 \rangle$ of a collinear determinant with $N_{\alpha} \ge N_{\beta}$, [`GEO-EQ-166`](../derivations/system/electron-counts.md#geo-eq-166); closed-shell singlet | Loos (2026), Eq. (1.245) and the text before it; Eq. (1.243) | Done 2026-12-08: the restatement in MahoQC symbols compared term by term with the source; an independent check of its consequence is `GEO-TR-005` below |
| High-spin target $\mathcal S = \mathcal M_S$ | Loos (2026), text introducing Eq. (1.246) | Done 2026-12-08: citation location corrected from Eq. (1.245) after review |

<a id="mathematical-correctness"></a>
## Mathematical correctness

The derivations [`nuclear-repulsion.md`](../derivations/system/nuclear-repulsion.md)
and [`electron-counts.md`](../derivations/system/electron-counts.md) are short
and were checked by inspection. A symbolic verification program,
[`verify_system.py`](../../tools/symbolic/verify_system.py) (SymPy, exact
arithmetic), checks each transformation separately:

- `GEO-TR-001`: with positive symbols $e$, $\epsilon_0$, $a_0$, $R_{AB}$ and
  integer symbols $Z_A$, $Z_B$, the expression of
  [`GEO-EQ-105`](../derivations/system/nuclear-repulsion.md#geo-eq-105) divided
  by [`GEO-EQ-104`](../derivations/system/nuclear-repulsion.md#geo-eq-104) minus
  [`GEO-EQ-106`](../derivations/system/nuclear-repulsion.md#geo-eq-106)
  simplifies to zero;
- `GEO-TR-002`: for symbolic charges and distances with $R_{AB} = R_{BA}$, the
  half double sum of [`GEO-EQ-107`](../derivations/system/nuclear-repulsion.md#geo-eq-107)
  minus [`GEO-EQ-109`](../derivations/system/nuclear-repulsion.md#geo-eq-109)
  is zero for $N_{\mathrm{nuc}} = 1, \ldots, 8$ (a finite check of an identity
  whose general proof is the relabelling argument in the derivation);
- `GEO-TR-003`: the linear system [`GEO-EQ-153`](../derivations/system/electron-counts.md#geo-eq-153)
  and [`GEO-EQ-158`](../derivations/system/electron-counts.md#geo-eq-158) has
  the unique solution [`GEO-EQ-159`](../derivations/system/electron-counts.md#geo-eq-159),
  [`GEO-EQ-160`](../derivations/system/electron-counts.md#geo-eq-160);
- `GEO-TR-004`: for all integers $0 \le N \le 300$ and $1 \le \mathcal M \le 302$,
  an exhaustive integer check that [`GEO-EQ-011`](../formulation/system/molecular-system.md#geo-eq-011)
  holds exactly when some pair of nonnegative integers $(N_{\alpha}, N_{\beta})$
  satisfies [`GEO-EQ-153`](../derivations/system/electron-counts.md#geo-eq-153)
  and [`GEO-EQ-158`](../derivations/system/electron-counts.md#geo-eq-158),
  found by enumeration of $N_{\alpha} = 0, \ldots, N$ rather than by the
  formula;
- `GEO-TR-005`: an exact check of the sufficiency proof that does not use
  [`GEO-EQ-166`](../derivations/system/electron-counts.md#geo-eq-166). For
  $K = 1, \ldots, 4$ spatial orbitals, the occupation-number space of $2K$
  spin orbitals is built with integer basis vectors; $\hat{\mathcal S}_x$,
  $\hat{\mathcal S}_y$, $\hat{\mathcal S}_z$ are formed as sums over
  electrons of the one-electron spin matrices (one half of the Pauli
  matrices), and $\hat{\mathcal S}^2$ as the sum of their squares, with exact
  rational and Gaussian-rational entries in SymPy. For every $N \le 2K$ and
  every $\mathcal M$ admissible by [`GEO-EQ-011`](../formulation/system/molecular-system.md#geo-eq-011)
  with $N_{\alpha} \le K$, the determinant $\Phi$ of the derivation
  (orbitals $1, \ldots, N_{\beta}$ doubly and $N_{\beta} + 1, \ldots, N_{\alpha}$
  singly occupied by $\alpha$ electrons) satisfies
  $\hat{\mathcal S}^2 \Phi - \mathcal S(\mathcal S + 1)\Phi = 0$ exactly and
  $\hat{\mathcal S}_z \Phi = \mathcal S \Phi$ exactly. For every inadmissible
  pair with $N \le 2K$, no eigenvalue $\mathcal S(\mathcal S + 1)$ of
  $\hat{\mathcal S}^2$ occurs in the $N$-electron space, which checks
  necessity independently of [`GEO-EQ-164`](../derivations/system/electron-counts.md#geo-eq-164).

The program states its assumptions (positivity, integrality) in its header,
as [`AGENTS.md`](../../AGENTS.md) requires, and is registered with CTest as
`symbolic-system`; without SymPy it exits with status 77 and is reported as
skipped. For the inadmissible pairs of `GEO-TR-005` it checks
$1 \le \mathcal M \le 2K + 2$, a range the plan left open; $\mathcal M - 1 = 2K + 1$
exceeds every $N \le 2K$. Result (2026-12-08): 430 checks, no failure;
`python3 tools/symbolic/verify_system.py` takes about 16 seconds.

<a id="implementation-correctness"></a>
## Implementation correctness

All tests run for every enabled real type, in the plain and the hostile
environment ([`README.md`](README.md#hostile-environment)). Expected values
come from a generator, [`system-test-values.py`](../../tools/reference/system-test-values.py), which
uses Python's `fractions` for exact rational arithmetic and `mpmath` for
high-precision evaluation, and does not call MahoQC. It writes a header of
test data with the command stated in both files, as
[`io-test-values.py`](../../tools/reference/io-test-values.py) does for `io`.

<a id="element-table"></a>
### Element table

- The generator reads the 118 symbols from the table of
  [`GEO-DEF-001`](../formulation/system/molecular-system.md#geo-def-001) in the
  formulation document itself and writes them as test data. The test checks
  `atomic_number(symbol) == Z` and `element_symbol(Z) == symbol` for all 118,
  so that a change of either the code or the formulation fails the test.
- Rejected strings: `D`, `T`, `X`, `Xx`, `Uue`, `h`, `HE`, `he`, the empty
  string, and every two-letter string of the form upper case followed by lower
  case that is not in the list (enumerated by the generator).
- `element_symbol(0)` and `element_symbol(119)` throw `internal_error`.

<a id="electron-counts"></a>
### Electron counts

- Exhaustive over $1 \le \sum_A Z_A \le 40$, $-5 \le \mathcal Q \le 45$, and
  $1 \le \mathcal M \le 45$: acceptance or rejection, the counts when accepted,
  and the error location and message when rejected, against the generator's
  enumeration oracle (the `GEO-TR-004` route, not the formulas).
- Edge cases: $N = 0$ with $\mathcal M = 1$ (accepted, counts $0, 0, 0$) and
  with $\mathcal M = 2$ (rejected); $\mathcal Q$ at the minimum of
  `std::int64_t` (overflow error); $\mathcal M$ at the maximum of
  `std::int64_t` (rejected without overflow); $\mathcal M - 1 = N$ (accepted,
  $N_{\beta} = 0$).
- Order of checks: an input with an unknown element and an inadmissible charge
  reports the element; an input with an inadmissible charge and coincident
  nuclei reports the charge.

<a id="method-and-basis-in-the-input"></a>
### `method` and `basis` in the input

- An input with `method` and `basis` objects of arbitrary content (including
  nested objects and keys that no module defines yet) succeeds, gives the same
  `results` as the input without them, and echoes both objects exactly as
  given ([`system.md`](../design/system.md#input-document)).
- A `method` or `basis` that is not an object is rejected by `io` with its
  existing error, which `mahoqc-system` reports unchanged.

<a id="nuclear-repulsion-oracles"></a>
### Nuclear repulsion energy

The oracles below do not evaluate the production expression in a second
implementation: they use exact rational values, or a high-precision evaluation
from the decimal input that shares no code with MahoQC and serves as an
independent numerical reference.

1. **Rational geometries.** Positions in bohr with small integer coordinates
   are exact in every type, and when all distances are integers every
   difference, square, sum, and square root in the production evaluation is
   exact. The exact energy is a rational number from `fractions`; the expected
   result for each type is the energy rounded to that type, and the tolerance
   is the bound for $m$ terms ([Tolerances](#tolerances)). Planned
   geometries:
   - a 3-4-5 right triangle, $(0,0,0)$, $(3,0,0)$, $(0,4,0)$, with distances
     3, 4, 5;
   - a tetrahedron $(0,0,0)$, $(0,0,6)$, $(0,8,0)$, $(6,2,3)$ with distances
     6, 8, 7, 10, 7, 9;
   - the same shapes with element choices from $Z = 1$ to $Z = 118$, including
     `Og`, so that large charge products occur;
   - a single atom ($E_{\mathrm{nuc}} = 0$ exactly, written `0e+00`).
   For two atoms the result is a single correctly rounded division and must
   equal the exactly rounded value bit for bit.
2. **High-precision reference.** For geometries with irrational distances,
   including coordinates in angstrom, the generator evaluates
   [`GEO-EQ-004`](../formulation/system/molecular-system.md#geo-eq-004) with
   `mpmath` at 2000 bits (1000 bits in the plan, which do not resolve the unit
   roundoff of `mpfr` at 1024 bits; see the generator) from the decimal input,
   converting angstrom with the
   exact decimal `bohr_radius` of
   [`units-and-constants.md`](../design/units-and-constants.md) ("Adjusted
   constants").
   The comparison tolerance combines the evaluation bound and the input
   bound of [`system.md`](../design/system.md#precision) for the type as
   stated under [Tolerances](#tolerances).
3. **`mpfr` at several precisions.** Cases 1 and 2 are also run with `mpfr` at
   256, 512, and 1024 bits, against the same exact or 2000-bit values, each with
   the bound for its precision. This checks that the code follows the
   precision of the numerical context and that the error shrinks with $u$.
4. **Invariants.**
   - Reflection of every coordinate's sign, $x \to -x$: bitwise identical
     result, because every difference changes sign exactly and its square is
     unchanged.
   - Scaling of every coordinate by 2: bitwise exactly half the energy, away
     from underflow and overflow, because scaling by a power of two is exact.
   - Translation by an integer vector of a geometry with small integer
     coordinates: bitwise identical, because the differences are exact.
   - Permutation of the atoms and permutation of the axes: equal within the
     evaluation bound only, because the order of additions changes; the test
     checks the bound, not equality.
5. **Summation order.** The geometries of this test have exact distances:
   atoms on one axis at integer positions in bohr (every distance is then a
   difference of integers), or scaled copies of the 3-4-5 triangle and of the
   tetrahedron of case 1, with every coordinate and every distance an integer
   below $2^{24}$. Every coordinate, difference, square, sum of squares, and
   square root in the production evaluation is then exact in binary32, so each
   computed term is the correctly rounded quotient $Z_A Z_B / R_{AB}$ of exact
   operands. The geometry is chosen so that its terms differ by many orders of
   magnitude and recursive summation in the specified order and in reverse
   order round differently in binary32. The test checks that the result
   equals the value of recursive summation in the specified order of the
   correctly rounded terms, computed by the generator by emulating binary32
   rounding of each division and each addition from exact rationals. This
   verifies the fixed order of [`system.md`](../design/system.md#evaluation)
   without reproducing the production code. The generator checks that every
   distance is an integer and fails otherwise, because with an inexact
   distance the emulated terms would not be those of the production code.
6. **Errors.** Every row of the error table of
   [`system.md`](../design/system.md#validation-and-errors), with kind,
   location, and message, for inline and XYZ geometries; two coordinates
   `"1"` and `"1.00000001"` that coincide in binary32 but not in binary64
   (error in the first, success in the second); positions $10^{-30}$ bohr
   apart in binary32 (`invalid_input` at `system.geometry.atoms[1]`, or at
   `system.geometry.file` with both lines for an XYZ geometry) and in binary64
   (success); coordinate differences of $10^{20}$ bohr in binary32
   (`invalid_input`, square not finite) and in binary64 (success); positions
   $0$ and $10^{-200000000}$ bohr in `mpfr` at 256 bits (`invalid_input`, the
   underflow check of [`system.md`](../design/system.md#range-of-the-scalar-type)).
   The running-sum error is not reachable with a geometry of practical size and
   is tested through a test seam that supplies the terms, documented with the
   test.

<a id="implementation-record"></a>
### Implementation record

The tests exist and pass (2026-12-08) in the configurations `binary32` and
`binary64` with GCC (Debug with sanitizers) and with Clang (Release), and with
all four types with GCC (Debug with sanitizers, and Release):

| Test (CTest name) | File | Plan items |
| --- | --- | --- |
| `system-elements` | [`test_elements.cpp`](../../modules/system/tests/test_elements.cpp) | [Element table](#element-table) |
| `system-electron_counts` | [`test_electron_counts.cpp`](../../modules/system/tests/test_electron_counts.cpp) | [Electron counts](#electron-counts) |
| `system-molecule`, or `system-molecule-mpfr-256`, `-512`, `-1024` | [`test_molecule.cpp`](../../modules/system/tests/test_molecule.cpp) | [Nuclear repulsion energy](#nuclear-repulsion-oracles), cases 1 to 6; the order of checks |
| `system-binary32_adequacy` | [`test_binary32_adequacy.cpp`](../../modules/system/tests/test_binary32_adequacy.cpp) | [Binary32 adequacy](#binary32-adequacy) |
| `mahoqc-system-executable` | [`test_mahoqc_system.py`](../../apps/system/tests/test_mahoqc_system.py) | The executable; [`method` and `basis` in the input](#method-and-basis-in-the-input) |
| `symbolic-system` | [`verify_system.py`](../../tools/symbolic/verify_system.py) | [Mathematical correctness](#mathematical-correctness) |

Each test except `symbolic-system` also runs in the hostile environment
(`-hostile-environment`). The reference data are in
[`reference_values.hpp`](../../modules/system/tests/reference_values.hpp),
regenerated with
`python3 tools/reference/system-test-values.py --header > modules/system/tests/reference_values.hpp`
(about two minutes); a regeneration on 2026-12-08 reproduced the file byte for
byte. The energy comparisons evaluate the tolerance of [Tolerances](#tolerances)
in the scalar type under test and against the reference rounded to that type;
to cover these two roundings, $k$ is increased by 2 (for example
$k = m + 8$ in place of $m + 6$). The first unit covers the rounding of the
reference; the second covers the at most twelve relative roundings of the
tolerance arithmetic and of the comparison on any term, provided every
tolerance is at most $1/16$, which the tests check. The argument is written out
in [`test_molecule.cpp`](../../modules/system/tests/test_molecule.cpp)
("Tolerances"). The test seams of the running-sum and term
checks are `detail::add_term` and `detail::pair_term` of
[`molecule.hpp`](../../modules/system/include/mahoqc/system/molecule.hpp).

Added after review (2026-12-08), each closing a gap that a mutation of the
code had passed:

- the association $s = (d_x^2 + d_y^2) + d_z^2$ of
  [`system.md`](../design/system.md#evaluation), step 2: `detail::squared_distance`
  for $\mathbf d = (d_x, 1, 1)$ with $d_x^2$ a multiple of 4 in $[2^p, 2^{p+1})$,
  where the specified association gives $d_x^2$ exactly and the other gives
  $d_x^2 + 2$ (in `system-molecule`, every type and `mpfr` precision);
- the first electron count beyond the range of `std::int64_t`, $N = 2^{63}$,
  for two splits of $\sum_A Z_A$ and $\mathcal Q$, and the largest count,
  $N = 2^{63} - 1$, for a second split (in `system-electron_counts`);
- a binary128 geometry with a component square below the smallest normal
  number, `subnormal-binary128`, so that the $(m + 9)$ bound is exercised in
  binary128 as well; the generator now records per IEEE type whether the
  reader accepts the coordinates;
- in `mahoqc-system-executable`: the exact usage message; the thread count of
  the provenance record for `threads` 1 and 2 with `OPENBLAS_NUM_THREADS=3`,
  which the setting must override (1 for `binary128` and `mpfr`); and a
  `threads` value above the range of `int`, reported as `invalid_input` at
  `numerics.threads` ([`system.md`](../design/system.md#the-executable-mahoqc-system)).

A build with a serial BLAS (`MAHOQC_BLAS_SERIAL=ON` and a library without
`openblas_set_num_threads`) could not be configured here, because the only
ILP64 BLAS installed is OpenBLAS. Its behaviour is therefore checked by hand
when such a build is made: `mahoqc-system` with `"threads": 2` must give an
error document of kind `invalid_input` at `numerics.threads` for every scalar
type, and `"threads": 1` must succeed with `linear_algebra` 1 in the
provenance. The executable test skips, with a message, the requests of two
threads that such a build rejects.

<a id="tolerances"></a>
### Tolerances

Every tolerance of the energy is of kind `floating_point` and is derived from
the bounds of [`system.md`](../design/system.md#precision), with
$m = N_{\mathrm{nuc}}(N_{\mathrm{nuc}} - 1)/2$ and $u = 2^{-p}$.

- **Evaluation from stored positions:** relative
  $e_{\mathrm{ev}} = k u / (1 - k u)$ with $k = m + 6$, or $k = m + 9$ when the
  generator finds that some component square $d_k^2$ of the geometry lies below
  the smallest normal number of the type
  ([`system.md`](../design/system.md#range-of-the-scalar-type)).
- **Input, when the reference is computed from the decimal input:** relative
  $e_{\mathrm{in}} = \varepsilon / (1 - \varepsilon)$ with
  $\varepsilon = \kappa \max_{A<B} (\lVert \mathbf R_A \rVert + \lVert \mathbf R_B \rVert) / R_{AB}$,
  $\kappa = u$ for bohr and $\kappa = \gamma_3 = 3u/(1 - 3u)$ for angstrom.
  The generator requires $\varepsilon < 1$ and rejects a geometry for which it
  is not, since the input then bounds nothing. The linearized form
  $\varepsilon$ is not used: in the binary32 runs far from the origin
  $\varepsilon$ is not small.
- **Combined:** the two errors multiply, so the relative tolerance is
  $(1 + e_{\mathrm{ev}})(1 + e_{\mathrm{in}}) - 1$, evaluated in the tests as
  $e_{\mathrm{ev}} + e_{\mathrm{in}} + e_{\mathrm{ev}} e_{\mathrm{in}}$, the
  same number, so that every rounding of the tolerance arithmetic is relative.

Where an exact result is predicted (rational geometries with two atoms,
invariants stated as bitwise), the comparison is exact. No tolerance is
adjusted to make a test pass.

<a id="binary32-adequacy"></a>
## Binary32 adequacy

Owner decision 7 requires that the adequacy of binary32 be established against
`mpfr`. The check is:

1. For a series of constructed molecules of increasing size, from 2 to about
   1000 atoms (extended after review to about 10000 atoms, [beyond the a priori
   bound](#beyond-the-a-priori-bound)) (for example linear chains and cubic lattice fragments of
   hydrogen and carbon atoms with stated spacing, and the same placed far from
   the origin), compute $E_{\mathrm{nuc}}$ in binary32, binary64, and `mpfr` at
   256 bits from identical input.
2. Record for each molecule the relative error of binary32 and binary64
   against `mpfr`, separated into the error from rounding the input (binary32
   evaluation of the positions as stored, compared with `mpfr` evaluation of
   the same stored binary32 positions) and the error of the evaluation.
3. Check that every error lies within the bound of
   [`system.md`](../design/system.md#precision). A violation is a defect.
4. Report the observed errors against size, in hartree and relative, in this
   record.

**Results (2026-12-08).** `system-binary32_adequacy` in the GCC Release
build with all four types, against `mpfr` at 256 bits, which agrees with the
`mpmath` references of the generator within its own bound. Every error lies
within its bound. Errors of binary32 from the decimal input, total and split
into input and evaluation, relative unless stated. The last column is the
evaluation bound of [`system.md`](../design/system.md#precision),
$\gamma_{m+6}$; the test checks the evaluation error against $\gamma_{m+8}$,
which adds the comparison margin of the [implementation record](#implementation-record),
and prints both:

| Molecule | Atoms | $E_{\mathrm{nuc}}$ / hartree | Total | Input | Evaluation | Total / hartree | Design bound $\gamma_{m+6}$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `h-chain-2` | 2 | 0.714 | 2.4e-08 | 1.7e-08 | 6.8e-09 | 1.7e-08 | 4.2e-07 |
| `h-chain-2-far` | 2 | 0.714 | 1.1e-06 | 1.1e-06 | 2.9e-08 | 7.6e-07 | 4.2e-07 |
| `h-chain-10` | 10 | 13.8 | 3.8e-08 | 2.0e-08 | 1.7e-08 | 5.2e-07 | 3.0e-06 |
| `h-chain-10-far` | 10 | 13.8 | 1.7e-07 | 1.5e-07 | 1.8e-08 | 2.3e-06 | 3.0e-06 |
| `h-chain-100` | 100 | 299 | 3.6e-06 | 1.5e-08 | 3.6e-06 | 1.1e-03 | 3.0e-04 |
| `h-chain-100-far` | 100 | 299 | 4.3e-06 | 1.2e-08 | 4.3e-06 | 1.3e-03 | 3.0e-04 |
| `h-chain-1000` | 1000 | 4632 | 5.8e-05 | 5.6e-09 | 5.8e-05 | 0.27 | 3.1e-02 |
| `h-chain-1000-far` | 1000 | 4632 | 5.9e-05 | 5.8e-09 | 5.9e-05 | 0.27 | 3.1e-02 |
| `c-lattice-8` | 8 | 283 | 2.0e-07 | 3.3e-08 | 1.7e-07 | 5.7e-05 | 2.0e-06 |
| `c-lattice-8-far` | 8 | 283 | 4.2e-07 | 5.3e-07 | 1.1e-07 | 1.2e-04 | 2.0e-06 |
| `c-lattice-125` | 125 | 35111 | 4.9e-06 | 1.8e-08 | 4.9e-06 | 0.17 | 4.6e-04 |
| `c-lattice-125-far` | 125 | 35111 | 4.9e-06 | 2.5e-07 | 4.7e-06 | 0.17 | 4.6e-04 |
| `c-lattice-125-angstrom-far` | 125 | 34988 | 1.2e-06 | 4.6e-07 | 1.7e-06 | 4.3e-02 | 4.6e-04 |
| `c-lattice-1000` | 1000 | 1157184 | 2.7e-04 | 6.2e-09 | 2.7e-04 | 314 | 3.1e-02 |
| `c-lattice-1000-far` | 1000 | 1157184 | 2.7e-04 | 6.7e-08 | 2.7e-04 | 314 | 3.1e-02 |

The chains have a spacing of 1.4 bohr and the lattices of 2.9 bohr (1.54
angstrom for the angstrom lattice); "far" places the first atom 100 bohr
(500 angstrom for the angstrom lattice) from the origin. The input part
can exceed the total because the two parts have opposite signs. For
binary64 the largest relative error over the series is $1.3 \times 10^{-12}$
(`c-lattice-1000`, $1.5 \times 10^{-6}$ hartree). Over the binary32-representable
geometries of the [nuclear repulsion tests](#nuclear-repulsion-oracles), the
largest binary32 errors are $1.2 \times 10^{-5}$ relative (`water-angstrom-far`,
dominated by the input) and $4.1 \times 10^{-3}$ hartree (`line-og-og-h`).
The observed evaluation errors are 12 (`c-lattice-8`) to 530 (`h-chain-1000`)
times below the design bound $\gamma_{m+6}$. The ratio does not grow
steadily with size, and it cannot be extrapolated beyond the series: see
the next section.

<a id="beyond-the-a-priori-bound"></a>
### Beyond the a priori bound

**Where the bound ends.** The bound $\gamma_{m+6} = (m + 6)u / (1 - (m + 6)u)$
of [`system.md`](../design/system.md#precision) exists only while
$(m + 6)u < 1$, that is, with $m = N_{\mathrm{nuc}}(N_{\mathrm{nuc}} - 1)/2$,
while

$N_{\mathrm{nuc}}(N_{\mathrm{nuc}} - 1) < 2(1/u - 6)$.

For binary32 ($u = 2^{-24}$, $1/u - 6 = 16777210$) this holds up to
$N_{\mathrm{nuc}} = 5793$ and fails from $N_{\mathrm{nuc}} = 5794$; for binary64
($u = 2^{-53}$) it fails from about $N_{\mathrm{nuc}} = 1.34 \times 10^8$
($2^{27}$). Beyond that size MahoQC states no error bound for binary32; well
before it the bound exceeds any useful accuracy ($\gamma_{m+6} = 0.29$ at
2744 atoms).

**Stagnation.** Recursive summation adds each term to the running sum
$\hat E$. A term $t$ below half the spacing of the type at $\hat E$ is lost
completely, and that half spacing lies between $u\hat E/2$ and $u\hat E$; so every
term $t \le u\hat E/2$ is lost, and terms a little larger lose most of their
digits. For $m$ terms of comparable size, $\hat E$ after $k$ terms is about $k$
times a term, so the terms stop counting once $k$ reaches between $1/u$ and
$2/u$: stagnation sets in at $m u \approx 1$, the same size at which the bound
ends. The Coulomb terms are not of comparable size, and the small terms of
distant pairs are lost earlier. In the 10648-atom lattice below,
$\hat E \approx 4 \times 10^7$ hartree near the end, so every term below about
1.2 hartree, $Z_A Z_B / R_{AB} = 36 / R_{AB}$ for $R_{AB} \gtrsim 30$ bohr, is
dropped, and most pairs of a lattice 61 bohr across are that far apart.

**Measurements (2026-12-08).** `system_test_binary32_adequacy --large` in the
GCC Release build with all four types (`build/pi-full-release`), against
`mpfr` at 256 bits evaluated from the decimal input, which agrees with the
generator's grouped `mpmath` reference to $4 \times 10^{-72}$ or better. The input
part uses the generator's binary64 evaluation from the positions as binary32
stores them, whose relative error is below $5 \times 10^{-16}$
([generator](../../tools/reference/system-test-values.py), "The large
molecules"). The run took 5.5 minutes, almost all in `mpfr`, and is not
registered with CTest. The references are in
[`large_series_values.hpp`](../../modules/system/tests/large_series_values.hpp),
written by
`python3 tools/reference/system-test-values.py --large-header > modules/system/tests/large_series_values.hpp`
(about one minute; needs numpy in addition to mpmath). Spacings as in the
series above, all at the origin, in bohr:

| Molecule | Atoms | $m$ | $(m + 6)u$ | $E_{\mathrm{nuc}}$ / hartree | binary32 / hartree | Relative error of binary32 | Input part | Evaluation part | Design bound $\gamma_{m+6}$ | Relative error of binary64 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `c-lattice-2744` | 2744 | 3763396 | 0.22 | 6253012.27 | 6260349 | +1.2e-03 | 6.3e-10 | 1.2e-03 | 0.29 | 3.3e-12 |
| `h-chain-3000` | 3000 | 4498500 | 0.27 | 16250.89 | 16313.28 | +3.8e-03 | 5.7e-09 | 3.8e-03 | 0.37 | 2.3e-12 |
| `c-lattice-5832` | 5832 | 17003196 | 1.01 | 22011517.3 | 22345742 | +1.5e-02 | 3.0e-09 | 1.5e-02 | none | 4.6e-12 |
| `h-chain-10000` | 10000 | 49995000 | 2.98 | 62768.61 | 53006.88 | -1.6e-01 | 1.2e-08 | 1.6e-01 | none | 1.7e-11 |
| `c-lattice-10648` | 10648 | 56684628 | 3.38 | 60093059.2 | 41454104 | -3.1e-01 | 2.7e-09 | 3.1e-01 | none | 2.3e-11 |

The sign is that of binary32 minus `mpfr`. Up to about 6000 atoms the
binary32 result is too large, by $1.2 \times 10^{-3}$ to $1.5 \times 10^{-2}$:
the roundings of the running sum do not cancel here, and the error is
already 4 to 56 times the largest error of the series (2.7e-04 at 1000 atoms).
At about $10^4$ atoms stagnation dominates and the result is 16 % (chain) and
31 % (lattice) too small, with status `success` and no warning. The input part
stays below $1.2 \times 10^{-8}$ throughout; the error is the summation's. Where the
bound exists (2744 and 3000 atoms) the errors lie within it, 95 to 250 times
below it. binary64 stays within $2.3 \times 10^{-11}$ relative
($1.4 \times 10^{-3}$ hartree for the 10648-atom lattice), far inside its own
bound ($6.3 \times 10^{-9}$ there).

These measurements change neither the summation nor the checks of the
executable: as stated below, the criterion for binary32 and any remedy are the
owner's decision.

Whether the observed binary32 accuracy is adequate needs a requirement that
MahoQC does not yet state; the criterion is an open question for the owner
([notes](../notes/system/m1-system-notes.md#open-questions)). If binary32 is
found inadequate, the options are a recorded change of the summation in the
design, or a statement that binary32 results of `mahoqc-system` serve testing
only. Neither is chosen in advance.

<a id="black-box-comparison"></a>
## Black-box comparison

For the regression molecules, $E_{\mathrm{nuc}}$ will be compared with the
values printed by at least one external quantum chemistry program, run as a
black box under [`SOURCE_INDEPENDENCE.md`](../../SOURCE_INDEPENDENCE.md#black-box-numerical-validation):
only documented inputs and printed outputs are used, and the program, version,
date, input written for it, units, and printed digits are recorded in the
`external-reference.json` of each case
([`regression-harness.md`](../design/regression-harness.md), "External reference").

External programs may use other values of the Bohr radius to convert
angstrom. The comparison input therefore gives the geometry in bohr where the
external program accepts it, so that the comparison tests the formula and not
the conversion factor. The bohr coordinates are computed by the test-value
generator, not by MahoQC, from the decimal angstrom values and the exact
decimal Bohr radius of CODATA 2022, and written with enough digits that their
rounding is negligible against the comparison tolerance. Where only
angstrom is accepted, the record states the conversion factor the program
documents, and the expected deviation is computed from it. A disagreement is
handled by the route of [`AGENTS.md`](../../AGENTS.md) ("Black-box external validation"),
never by changing the external value. Agreement is a cross-check, not
verification by itself.

## Regression cases and samples

<a id="regression-cases"></a>
### Planned regression cases (`regressions/M000001/`)

Each case runs `mahoqc-system` on a geometry from `regressions/molecules/`
(XYZ, angstrom) and compares `results.nuclear_repulsion_energy` with the
tolerance of [Tolerances](#tolerances) for each listed scalar type, and
`results.electron_count`, `results.alpha_electron_count`, and
`results.beta_electron_count` exactly, as integers
([`regression-harness.md`](../design/regression-harness.md#integer-results)).
Every
molecule is constructed by a rule stated in its provenance record, with
`kind` `constructed`
([`regression-harness.md`](../design/regression-harness.md), "Molecule provenance").

| Case | Molecule | Charge, multiplicity | Covers |
| --- | --- | --- | --- |
| `system-h-doublet` | One H atom | 0, 2 | One atom: $E_{\mathrm{nuc}} = 0$; odd $N$ |
| `system-h-cation` | One H atom | 1, 1 | $N = 0$ |
| `system-h2-singlet` | H₂ | 0, 1 | Two atoms |
| `system-h2-cation` | H₂ | 1, 2 | Positive charge, doublet |
| `system-water-singlet` | H₂O | 0, 1 | Three atoms |
| `system-water-anion` | H₂O | -1, 2 | Negative charge |
| `system-o2-triplet` | O₂ | 0, 3 | $N_{\alpha} > N_{\beta}$ with even $N$ |
| `system-benzene-singlet` | C₆H₆ | 0, 1 | Twelve atoms, 66 pairs |
| `system-uf6-singlet` | UF₆ | 0, 1 | Large nuclear charges |
| `system-og-singlet` | One Og atom | 0, 1 | $Z = 118$ |

Each case lists `binary64`, `binary32`, and `mpfr-256`, and `binary128` when
the harness enables it. Error inputs are not regression cases, because the
harness compares quantities of successful runs; they are covered by the unit
tests above.

Every case name follows `<method>-<molecule>-<variant>` with the electronic
state (`doublet`, `singlet`, `triplet`, `cation`, `anion`) as the variant;
later cases of this milestone keep that convention.

<a id="integer-comparison-in-the-harness"></a>
### Exact comparison of integer results (planned tool change)

The electron counts are plain JSON integers, not quantities with a unit. By
owner decision of 2026-12-08 the regression harness compares integer results
exactly, with no tolerance; the rule is specified in
[`regression-harness.md`](../design/regression-harness.md#integer-results).
The tools are changed in the implementation stage of M1, before the cases
above are added, as follows:

| Tool or module | Change | Test it needs |
| --- | --- | --- |
| `tools/mahoqc_regression/documents.py` (comparison specification) | Accept an entry with `integer` in place of `tolerance`; require exactly one of the two; require every value of the `integer` map to be the string `exact` and its keys to be the scalar types of the case | Valid entry accepted; entry with both or neither member, a value other than `exact`, a `unit`, or keys that differ from the other entries rejected with a problem naming the entry |
| Comparison of one result (`compare-output`, `run-regression`) | For an `integer` entry, require a JSON integer at the path in both documents, at most 19 digits, and compare the two integers for equality; no rounding to the scalar type and no unit | Equal integers pass; integers differing by 1 fail; a real number, a quantity object, an integer written with a fraction or exponent, a string, a missing path, and a 20-digit integer each fail with their own message |
| Report | Print the reference and the obtained integer and `exact` in place of the distance and tolerance | Report text of a passing and of a failing integer comparison |
| `update-reference` | Report an integer quantity as unchanged, or with its old and new value, in place of absolute and relative change | Report of an unchanged and of a changed count |
| Comparison of binary64 with a higher-precision self reference | Integers compared exactly in that comparison as well | A count that differs between the binary64 run and the `mpfr` self reference fails |
| `check-regression-files` | An external reference lists no `integer` entry | External reference with an integer quantity reported as a problem |

Until the tool change is made, the exhaustive enumeration oracle of the unit
tests ([Electron counts](#electron-counts)) is the only evidence for the
counts, and M1 does not close.

### Planned samples (`samples/M000001/`)

| Sample | Shows |
| --- | --- |
| `h2-inline-bohr` | An inline geometry in bohr, the input of [`system.md`](../design/system.md#input-document) |
| `water-xyz-file` | A geometry in an XYZ file in the sample directory |
| `oxygen-triplet` | A multiplicity other than 1 |
| `water-cation-mpfr` | A charged system computed with `mpfr` and `precision_bits` |

The samples have no `method` and no `basis` section, because `mahoqc-system`
does not use them; an input that has them is accepted and echoed
([`system.md`](../design/system.md#input-document)). Samples carry no
reference values.
