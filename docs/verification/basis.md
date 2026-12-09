# Verification of `basis`

Status: plan for milestone M2, written before implementation. It states how the
[`basis`](../design/basis.md) module is verified against the formulation
[`gaussian-basis.md`](../formulation/basis/gaussian-basis.md). What part A of
the implementation runs is listed in the
[Implementation record](#implementation-record); the checks made while drafting, with
temporary scripts outside the repository, are recorded in the
[notes](../notes/integrals/m2-integrals-notes.md#checks-made-while-drafting)
and are not verification evidence. The integrals over the basis functions are
verified in [`integrals.md`](integrals.md).

The three questions of [`README.md`](README.md) are kept apart: source
fidelity, mathematical correctness, and implementation correctness, the last
against oracles that do not share the implementation path.

<a id="source-fidelity"></a>
## Source fidelity

| Item | Source | Check |
| --- | --- | --- |
| Real solid harmonics: definition, normalization, Condon–Shortley phase ([`GBS-EQ-009`](../formulation/basis/gaussian-basis.md#gbs-eq-009), [`GBS-EQ-010`](../formulation/basis/gaussian-basis.md#gbs-eq-010)) | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest), Eqs. (6.4.14)–(6.4.21) | Planned: `GBS-TR-003` below compares with the real and imaginary parts of the source expressions, entered in the symbolic program from the source as written, for $\ell \le 6$. Done while drafting for $\ell \le 6$ (notes, check 1) |
| The polynomials themselves | MEST, Table 6.3 | Done (reviewer, 2026-12-09): the polynomials printed by `tools/symbolic/verify_gaussian_basis.py --print-solid-harmonics` for $\ell \le 4$ were compared with the table (MEST p. 211) entry by entry; all 25 agree exactly in coefficients, normalization, sign, and order $m = +\ell, \ldots, -\ell$. The differences are of writing only (for example $\tfrac{1}{2}\sqrt{5/2}$ printed as $\sqrt{10}/4$, and $r^2$ expanded). The table is not copied into any file |
| Order of the solid-harmonic components ([`GBS-EQ-012`](../formulation/basis/gaussian-basis.md#gbs-eq-012)) | MEST, Table 6.3 and the caption of Fig. 6.1 | Done while drafting: rows in decreasing $m$. Confirmed by the owner (decision 2 of 2026-12-09; [notes](../notes/integrals/m2-integrals-notes.md#open-questions)) |
| Cartesian order ([`GBS-EQ-003`](../formulation/basis/gaussian-basis.md#gbs-eq-003)) | Owner decision 2 | Planned: the test of [Orders](#orders) enumerates the owner's rule independently |
| Primitive normalization ([`GBS-EQ-005`](../formulation/basis/gaussian-basis.md#gbs-eq-005), [`GBS-EQ-006`](../formulation/basis/gaussian-basis.md#gbs-eq-006)) | [McMurchie and Davidson (1978)](../references/bibliography.md#mcmurchie-davidson-1978), Eqs. (2.2)–(2.3); [Obara and Saika (1986)](../references/bibliography.md#obara-saika-1986), Eq. (3) | Done while drafting: the product $\mathcal N_{\ell} \mathcal C_{\mathbf a}$ equals both |
| Coefficients refer to normalized primitives ([`GBS-AS-001`](../formulation/basis/gaussian-basis.md#gbs-as-001)) | Owner decision 3; the description of the data format | Planned at the first import: the statement of the Basis Set Exchange about its coefficients is read and recorded in the provenance record ([`basis.md`](../design/basis.md#what-the-owner-must-confirm)) |
| Data format members | The schema and format documentation of the Basis Set Exchange, an authorized interface specification ([`SOURCE_INDEPENDENCE.md`](../../SOURCE_INDEPENDENCE.md), "Interface Specifications Maintained as Source") | Planned at the first import, with the version consulted recorded in the provenance record ([`basis.md`](../design/basis.md#source-and-format)) |

<a id="mathematical-correctness"></a>
## Mathematical correctness

A symbolic program, `tools/symbolic/verify_gaussian_basis.py` (SymPy, exact
arithmetic), checks each transformation of
[`gaussian-basis-functions.md`](../derivations/basis/gaussian-basis-functions.md)
separately. Its header states the assumptions: exponents positive symbols,
powers nonnegative integers, $0 \le \ell \le 6$.

- `GBS-TR-001`: for every power triple with $\ell \le 6$ and a positive symbol
  $\xi$, the exact integral of $G_{\mathbf a}^2$ equals
  [`GBS-EQ-103`](../derivations/basis/gaussian-basis-functions.md#gbs-eq-103),
  and $\mathcal N_{\ell}^2 \mathcal C_{\mathbf a}^2$ times it simplifies to 1.
- `GBS-TR-002`: for three primitives with rational exponents and coefficients
  of both signs and $\ell = 0, \ldots, 6$, the exact norm of the contracted
  function equals [`GBS-EQ-107`](../derivations/basis/gaussian-basis-functions.md#gbs-eq-107),
  independently of the component.
- `GBS-TR-003`: [`GBS-EQ-114`](../derivations/basis/gaussian-basis-functions.md#gbs-eq-114)
  minus the real or imaginary part of
  [`GBS-EQ-108`](../derivations/basis/gaussian-basis-functions.md#gbs-eq-108)
  scaled by [`GBS-EQ-111`](../derivations/basis/gaussian-basis-functions.md#gbs-eq-111)
  is the zero polynomial for every $\ell \le 6$, $m$.
- `GBS-TR-004`: every $\mathsf S_{\ell m}$ is harmonic, and the exact
  Gaussian-weighted integrals of $\mathsf S_{\ell m} \mathsf S_{\ell m'}$ equal
  $\delta_{m m'}$ times that of $x^{2\ell}$; this checks
  [`GBS-EQ-115`](../derivations/basis/gaussian-basis-functions.md#gbs-eq-115)
  without spherical harmonics.
- `GBS-TR-005`: for a one-primitive shell of each $\ell \le 6$,
  $\mathsf U^{(\ell)T} S^{\mathrm{cart}} \mathsf U^{(\ell)}$ equals the
  identity exactly, with $S^{\mathrm{cart}}$ the exact Cartesian overlap block.

It is registered with CTest as `symbolic-gaussian-basis`; without SymPy it
exits with status 77 and is reported as skipped, as `symbolic-system` is.

<a id="implementation-correctness"></a>
## Implementation correctness

All tests run for every enabled real type, in the plain and the hostile
environment ([`README.md`](README.md#hostile-environment)). Expected values
come from a generator, `tools/reference/basis-test-values.py`, which uses
Python `fractions` and SymPy for exact values and `mpmath` for
high-precision ones, does not call MahoQC, and writes a header of test data,
as the generators of M0 and M1 do.

<a id="orders"></a>
### Orders

- `cartesian_components(l)` for $\ell \le 6$ equals the list the generator
  builds by sorting all triples of degree $\ell$ by decreasing $a_x$, then
  decreasing $a_y$ (owner decision 2 as stated, not
  [`GBS-EQ-003`](../formulation/basis/gaussian-basis.md#gbs-eq-003)); and
  `pos(a)` of [`GBS-EQ-003`](../formulation/basis/gaussian-basis.md#gbs-eq-003)
  is the index in that list.
- `spherical_components(l)` equals $\ell, \ell - 1, \ldots, -\ell$.

<a id="transformation-matrices"></a>
### Transformation matrices

- Every entry of $\mathsf U^{(\ell)}$, $\ell \le 6$, against the exact value
  $q_1 \sqrt{q_2}$ computed by the generator from SymPy polynomial expansion
  of [`GBS-EQ-009`](../formulation/basis/gaussian-basis.md#gbs-eq-009) (a
  different route from the integer accumulation of the design), evaluated at
  the working precision with `mpmath` and rounded once. Tolerance
  (floating-point): $4\varepsilon_p/(1 - 4\varepsilon_p)$ relative, with
  $\varepsilon_p = 2^{-p}$, from [`basis.md`](../design/basis.md#solid-harmonic-transformation);
  exact zeros exactly.
- $\mathsf U^{(0)} = (1)$ and $\mathsf U^{(1)}$ is the permutation
  $x, y, z \to x, z, y$, exactly.

<a id="normalization"></a>
### Normalization

- $\mathcal N_{\ell}(\xi)$, $\mathcal C_{\mathbf a}$, and
  $\mathcal N^{\mathrm c}$ for $\ell \le 6$ and exponents from $10^{-3}$ to
  $10^{7}$, against `mpmath` values of the closed forms at 100 digits,
  rounded once. Tolerances (floating-point): the bounds of
  [`basis.md`](../design/basis.md#precision); for $\mathcal N^{\mathrm c}$
  the bound uses the condition number of the sum, computed by the generator.
- Independently of the closed forms: the self-overlap of every contracted
  Cartesian and solid-harmonic function, computed by `integrals`, is 1
  within the bound of [`integrals.md`](integrals.md#tolerances)
  ([`GBS-EQ-018`](../formulation/basis/gaussian-basis.md#gbs-eq-018)).

<a id="shells-from-data-and-input"></a>
### Shells from data and input

- An entry with one angular momentum and three columns gives three shells in
  column order; an entry with angular momenta $(0, 1)$ and two columns gives
  an $s$ and a $p$ shell; any other combination is rejected.
- Primitives with zero coefficient text are omitted, in every type, and a
  column of zeros is rejected; `primitive_count` in the output is the number
  of primitives after the omission.
- `function_type` of a shell in the output is the text of the data entry's
  member, unchanged, and `null` for inline shells and for entries without it.
- The order of shells for a molecule with repeated elements follows
  [`GBS-DEF-002`](../formulation/basis/gaussian-basis.md#gbs-def-002).
- Every row of the error table of [`basis.md`](../design/basis.md#validation-and-errors):
  kind, location, and message.

<a id="data-files"></a>
### Data files

For every basis set in `index.json`: the SHA-256 of the file equals its
provenance record; the record has every member of
[`basis.md`](../design/basis.md#basis-set-data), including the terms; every
entry has the expected structure, positive exponents, and a nonzero
coefficient in every column; and the condition number of the normalization
sum of every shell is reported. The configure-time check of the embedded data
is tested by a build with a modified copy, which must fail.

## Regression cases and samples

The `basis` module is exercised by the cases and samples of `mahoqc-integrals`
([`integrals.md`](integrals.md#regression-cases-and-samples)); the output
member `results.basis` (counts and shell list) is compared exactly as integer
results.

<a id="implementation-record"></a>
## Implementation record

Part A of the M2 implementation (the `basis` module without the integrals)
exists, and its tests pass (2026-12-09) with GCC in Debug with address and
undefined-behaviour sanitizers (`binary32`, `binary64`), with Clang in Release
(`binary32`, `binary64`), and with GCC in Debug with sanitizers and in Release
with all four types (`binary128` and `mpfr` at 256 bits added):

| Test (CTest name) | File | Plan items |
| --- | --- | --- |
| `symbolic-gaussian-basis` | [`verify_gaussian_basis.py`](../../tools/symbolic/verify_gaussian_basis.py) | [Mathematical correctness](#mathematical-correctness): `GBS-TR-001` to `GBS-TR-005` |
| `basis-components` | [`test_components.cpp`](../../modules/basis/tests/test_components.cpp) | [Orders](#orders), [Transformation matrices](#transformation-matrices), [Normalization](#normalization) (closed forms) |
| `basis-basis_set` | [`test_basis_set.cpp`](../../modules/basis/tests/test_basis_set.cpp) | [Shells from data and input](#shells-from-data-and-input), including every row of the error table and the order of the checks |
| `basis-embedded_data` | [`test_embedded_data.cpp`](../../modules/basis/tests/test_embedded_data.cpp) | [Data files](#data-files): the structure of every embedded file, checked by the C++ reader; the number of embedded basis sets equals the number of entries of `index.json`, which CMake reads and passes to the test |
| `basis-data-records`, `basis-data-records-valid-fixture`, `basis-data-records-modified-fixture` | [`check-basis-data.py`](../../tools/check-basis-data.py) | [Data files](#data-files): records, SHA-256, structure, condition numbers, independent of the C++ reader |
| `basis-data-embedding`, `basis-data-embedding-modified` | [`MahoqcBasisData.cmake`](../../cmake/MahoqcBasisData.cmake) run as a script | [Data files](#data-files): the configure-time check accepts a matching file and fails on a modified copy |

The two tests of a modified fixture run through
[`MahoqcExpectFailure.cmake`](../../cmake/MahoqcExpectFailure.cmake), which
passes only when the command exits with a nonzero status and its output
contains the stated message. In `basis-basis_set`, the malformed-data cases
of a non-positive exponent and of a column of zeros are checked with their
full message, including the `<detail>` of
[`basis.md`](../design/basis.md#validation-and-errors); the normalization sum
that is not finite is checked in `binary32` with an inline coefficient of
$10^{20}$; and the fixture has elements with an effective core potential and
no electron shells, or an empty list of them, which give "has no functions"
because that check precedes the check of the potential.

The C++ tests also run in the hostile environment (`-hostile-environment`).
Their reference data are in
[`reference_values.hpp`](../../modules/basis/tests/reference_values.hpp),
regenerated with
`python3 tools/reference/basis-test-values.py --header > modules/basis/tests/reference_values.hpp`
(about one second; a regeneration on 2026-12-09 reproduced the file byte for
byte). Exponents and coefficients of the reference shells are dyadic
rationals of at most 24 significant bits, chosen for the tests, so that every
type stores them exactly. Each comparison applies a first-order bound
$b = c \varepsilon_p$ of [`basis.md`](../design/basis.md#precision) as
$b/(1 - b) + 2\varepsilon_p$ relative, the two extra units covering the
rounding of the reference to the type and of the tolerance product; the
bound of $\mathcal N^{\mathrm c}$ uses the generator's condition number.
The basis-set data of the tests are fixtures written for the tests, in the
test source and in [`tests/fixtures/basis-data/`](../../tests/fixtures/basis-data/README.md);
their numbers are not taken from any published basis set.

Part B of the M2 implementation adds the second item of
[Normalization](#normalization): the self-overlap of contracted functions,
computed by `integrals`, is compared with 1 (diagonal, both kinds) and with 0
(off the diagonal of the solid-harmonic block) within the tolerance of each
element, for one shell of three primitives with coefficients of both signs
for each $\ell = 0, \ldots, 6$ and for the shells of the whole test bases, in
`integrals-contracted` and `integrals-invariants`
([`integrals.md`](integrals.md#implementation-record)).

Not yet done:

- the comparison of the polynomials for $\ell \le 4$ with MEST Table 6.3 by a
  reviewer ([Source fidelity](#source-fidelity)) is not recorded yet;
- no basis-set data has been imported (part C), so `basis-data-records` and
  `basis-embedded_data` check an empty index (the latter that the build
  embeds no basis set); their checks of a file are exercised on the fixtures. The data-format members remain a design
  assumption until the first import.
