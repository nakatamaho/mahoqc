# The `basis` module

Status: draft for milestone M2, written before implementation. It becomes
normative when the owner accepts it with the milestone.

This document maps the formulation
[`gaussian-basis.md`](../formulation/basis/gaussian-basis.md) to the `basis`
module. It does not redefine the mathematics. It follows
[`architecture.md`](architecture.md), [`scalar-types.md`](scalar-types.md),
[`runtime-model.md`](runtime-model.md), and
[`input-output-schema.md`](input-output-schema.md). The integrals over the
basis functions are designed in [`integrals.md`](integrals.md), which also
specifies the executable `mahoqc-integrals`. Verification is planned in
[`basis.md`](../verification/basis.md). Working notes and open questions are in
[`m2-integrals-notes.md`](../notes/integrals/m2-integrals-notes.md). Symbols
follow [`notation.md`](../formulation/notation.md#gaussian-basis-functions-and-integrals);
$p$ is the precision of `Real` in bits and $\varepsilon_p = 2^{-p}$ its unit
roundoff (written $u$ in the M1 documents; $u$ is a summation index of
[`GBS-EQ-009`](../formulation/basis/gaussian-basis.md#gbs-eq-009) here).

## Responsibility and dependencies

`basis` is a layer-1 module ([`architecture.md`](architecture.md), "Modules").
For milestone M2 it

- holds the Gaussian basis-set data imported from the Basis Set Exchange and
  reads the `basis` section of an input document;
- builds, for a molecule, the shells of
  [`GBS-DEF-001`](../formulation/basis/gaussian-basis.md#gbs-def-001) in the
  order of [`GBS-DEF-002`](../formulation/basis/gaussian-basis.md#gbs-def-002);
- evaluates the normalization constants
  [`GBS-EQ-005`](../formulation/basis/gaussian-basis.md#gbs-eq-005) to
  [`GBS-EQ-007`](../formulation/basis/gaussian-basis.md#gbs-eq-007) and the
  primitive factors $\bar D_{\mu g}$ of
  [`GBS-EQ-019`](../formulation/basis/gaussian-basis.md#gbs-eq-019);
- provides the Cartesian order [`GBS-EQ-003`](../formulation/basis/gaussian-basis.md#gbs-eq-003),
  the solid-harmonic order [`GBS-EQ-012`](../formulation/basis/gaussian-basis.md#gbs-eq-012),
  and the matrices $\mathsf U^{(\ell)}$ of
  [`GBS-EQ-015`](../formulation/basis/gaussian-basis.md#gbs-eq-015).

Slater-type functions, which [`architecture.md`](architecture.md) also assigns
to `basis`, are added in M5.

The library depends on `core`, `io` (the JSON value of the `basis` section and
of the embedded data, and `io::visible_text` for messages), and `system` (the
nuclei of a `system::Molecule`). `system` is in the same layer; the dependency
is allowed because it is listed here ([`architecture.md`](architecture.md),
"Dependency rule"). `basis` does not depend on `linalg`: the matrices
$\mathsf U^{(\ell)}$ are small and are held as plain arrays.

## Scalar type

The basis functions are real ([`GBS-AS-004`](../formulation/basis/gaussian-basis.md#gbs-as-004)).
The templates are over `Real`, constrained by `mahoqc::RealScalar`, with
explicit instantiations for every enabled real type, as in
[`system.md`](system.md) ("Scalar type"). Exponents and coefficients are decimal
data ([`scalar-types.md`](scalar-types.md#decimal-data)): they are kept as
the decimal text of the data or input and converted once to `Real`, never
through `double`. Integer quantities (angular momenta, double factorials,
binomial coefficients, the fractions of the solid harmonics) are computed in
`std::int64_t` and enter real arithmetic through `math::from_integer<Real>`.

<a id="public-interface"></a>
## Public interface

The sketch fixes names, types, and contracts. Exact signatures may differ in
detail, but the contracts may not.

```cpp
namespace mahoqc::basis {

// Largest angular momentum accepted (see "Limits").
inline constexpr int max_angular_momentum = 6;

// Which functions a calculation uses; "both" requests the two sets.
enum class FunctionKind { cartesian, spherical, both };

// GBS-EQ-002 and GBS-EQ-003: the Cartesian power triples of a shell in
// MahoQC order; element pos(a) holds a.
std::vector<std::array<int, 3>> cartesian_components(int angular_momentum);
// GBS-EQ-012: the solid-harmonic indices m = l, l - 1, ..., -l.
std::vector<int> spherical_components(int angular_momentum);

// GBS-EQ-015 for one shell: U[pos(a) + rows * pos(m)], column-major,
// rows = (l + 1)(l + 2)/2, columns = 2l + 1. Evaluated as described under
// "Solid-harmonic transformation".
template <RealScalar Real> std::vector<Real> cartesian_to_spherical(int angular_momentum);

// GBS-DEF-001 after normalization.
template <RealScalar Real> struct Shell {
    Index atom_index = 0;               // nucleus A, position in the input, from 0
    std::array<Real, 3> center;          // R_A in bohr
    int angular_momentum = 0;            // l
    std::vector<Real> exponents;         // xi_g, g = 1..N_prim, in data order
    std::vector<Real> coefficients;      // D_g as given (normalized primitives)
    Real contraction_normalization;      // N^c, GBS-EQ-007
    std::vector<Real> primitive_factors; // N^c D_g N_l(xi_g): Dbar_{mu g} of GBS-EQ-019 without C_a
    std::optional<std::string> function_type; // text of the data member, unchanged; empty for inline shells
    std::string location;                // where the shell came from, for messages
};

// The basis of one molecule (GBS-DEF-002). Constructed only by
// make_basis_set, so every BasisSet satisfies GBS-AS-001 to GBS-AS-005.
template <RealScalar Real> class BasisSet {
  public:
    const std::vector<Shell<Real>>& shells() const noexcept;
    Index function_count(FunctionKind kind) const;            // K^cart or K^sph
    Index first_function(Index shell, FunctionKind kind) const; // offset of the shell
    FunctionKind requested() const noexcept;                  // from the input
    const BasisSetProvenance* data_provenance() const noexcept; // null for inline shells
};

// The parsed `basis` section (see integrals.md, "Input document").
struct BasisInput { /* name or inline shells as decimal text, function kind, locations */ };
BasisInput read_basis_input(const io::JsonValue& section);

// Builds the basis of a molecule. Throws mahoqc::Error as listed under
// "Validation and errors".
template <RealScalar Real>
BasisSet<Real> make_basis_set(const system::Molecule<Real>& molecule, const BasisInput& input);

} // namespace mahoqc::basis
```

Notes on the interface:

- The component normalization $\mathcal C_{\mathbf a}$ of
  [`GBS-EQ-006`](../formulation/basis/gaussian-basis.md#gbs-eq-006) depends on
  the component, not on the primitive, and is applied by `integrals` after the
  primitive sums ([`integrals.md`](integrals.md#evaluation-order)).
  `basis::component_normalization<Real>(a)` returns it.
- Coefficients and exponents are stored in the order of the data, including
  their decimal text in `BasisInput`, so that the output can identify them.
- A `Shell` holds its center by value; the shell does not refer back to the
  molecule.
- Clarified in implementation (M2 part A): the interface is split over the
  headers `components.hpp` (orders, counts, double factorials, the integer
  fraction of $\mathcal C_{\mathbf a}^2$), `normalization.hpp`
  ([Normalization](#normalization)), `solid_harmonics.hpp`
  ([Solid-harmonic transformation](#solid-harmonic-transformation); the exact
  entries are `solid_harmonic_entries(l)`), `basis_data.hpp` (the embedded
  data and the reading of one data file), `basis_input.hpp`, and
  `basis_set.hpp` under `modules/basis/include/mahoqc/basis/`.
  `detail::make_basis_set(molecule, input, library)` builds the basis from the
  basis-set data `library` in place of the embedded data, so that the tests
  can supply data files; `make_basis_set` calls it with
  `embedded_basis_sets()`.

<a id="limits"></a>
## Limits

The formulation holds for every $\ell$ (owner decision 1). The implementation
accepts $0 \le \ell \le 6$, the range that verification covers (owner decision
1), and rejects a shell with $\ell > 6$ with `unsupported` (owner decision 4 of
2026-12-09). The limit is the constant `max_angular_momentum`; raising it
requires extending the verification of [`basis.md`](../verification/basis.md)
and [`integrals.md`](../verification/integrals.md) first.

Within the limit every integer intermediate is small: $(2\ell - 1)!! \le 10395$,
$(\ell + \lvert m \rvert)! \le 12! < 2^{29}$, and the reduced fractions of the
solid-harmonic coefficients have numerators and denominators of at most 5280
([notes](../notes/integrals/m2-integrals-notes.md#checks-made-while-drafting),
check 2), which every supported type represents exactly, including binary32
($2^{24}$).

<a id="shells-from-basis-set-data"></a>
## Shells from basis-set data

An entry of the data has a list of angular momenta, a list of exponents
($n_{\mathrm{e}}$ decimal numbers), and a list of coefficient columns, each of
$n_{\mathrm{e}}$ decimal numbers. Following [`GBS-DEF-001`](../formulation/basis/gaussian-basis.md#gbs-def-001):

- one angular momentum and $n_{\mathrm{col}} \ge 1$ columns: $n_{\mathrm{col}}$
  shells of that angular momentum, one per column, in column order (a general
  contraction);
- $n_{\mathrm{col}} \ge 2$ angular momenta and exactly $n_{\mathrm{col}}$
  columns: $n_{\mathrm{col}}$ shells, the $k$-th with the $k$-th angular
  momentum and the $k$-th column (for example an $s$ and a $p$ shell sharing
  exponents);
- anything else is an error in the data.

Each shell keeps the text of the entry's `function_type` member, if present,
for the output ([`integrals.md`](integrals.md#the-executable-mahoqc-integrals),
"Output document").

A primitive whose coefficient text denotes zero (for example `0.0` or
`0.0000000E+00`) contributes the term zero to the shell and is omitted from
it; this is exact and only saves work. It is decided on the decimal text, not
after conversion, so that the shell has the same primitives in every scalar
type. The primitive count $N_{\mathrm{prim}}$ of the shell, used by every
formula and written as `primitive_count` in the output, is the number of
primitives that remain. A column of zeros only is rejected
([`GBS-AS-003`](../formulation/basis/gaussian-basis.md#gbs-as-003)).

Within a nucleus the shells follow the entries of the data in their order,
and within an entry the order above, which is
[`GBS-DEF-002`](../formulation/basis/gaussian-basis.md#gbs-def-002). The
nuclei follow the input order of the molecule.

<a id="normalization"></a>
## Normalization

All arithmetic is in `Real`, rounding to nearest, without contraction into
fused multiply-add ([`scalar-types.md`](scalar-types.md), "Floating-point
environment"). The order of operations is fixed:

- $\mathcal N_{\ell}(\xi)$, [`GBS-EQ-005`](../formulation/basis/gaussian-basis.md#gbs-eq-005):
  `q = (2ξ)/π` with $\pi$ from `math::pi<Real>()`; $(2\xi/\pi)^{3/4}$ as
  `sqrt(q * sqrt(q))`; $(4\xi)^{\ell/2}$ as `integer_power(4ξ, ℓ/2)` for even
  $\ell$, times `sqrt(4ξ)` for odd $\ell$; divided by
  `sqrt(from_integer((2ℓ-1)!!))`.
- $\mathcal C_{\mathbf a}$, [`GBS-EQ-006`](../formulation/basis/gaussian-basis.md#gbs-eq-006):
  `sqrt(from_integer(n) / from_integer(d))`, with $n/d$ the reduced fraction
  of double factorials, computed in integers.
- $\mathcal N^{\mathrm c}$, [`GBS-EQ-007`](../formulation/basis/gaussian-basis.md#gbs-eq-007):
  for each pair $(g, g')$ in the order $g = 1, \ldots, N_{\mathrm{prim}}$
  outer and $g' = 1, \ldots, N_{\mathrm{prim}}$ inner,
  $\rho_{gg'} = 2\sqrt{\xi_g \xi_{g'}}/(\xi_g + \xi_{g'})$ (local symbol)
  as `2 * sqrt(ξ_g * ξ_g') / (ξ_g + ξ_g')`, the power
  $\rho_{gg'}^{\ell + 3/2}$ as `integer_power(ρ, ℓ + 1) * sqrt(ρ)`, and the
  term $D_g D_{g'} \rho_{gg'}^{\ell + 3/2}$ added to one accumulator by recursive
  summation; then $\mathcal N^{\mathrm c} = 1/\sqrt{\text{sum}}$.
- The primitive factor is `(N^c * D_g) * N_l(ξ_g)`.

The sum of [`GBS-EQ-007`](../formulation/basis/gaussian-basis.md#gbs-eq-007)
is a quadratic form of the normalized-primitive overlap matrix, which is
positive definite for distinct exponents; terms of both signs occur when
coefficients of both signs occur. A computed sum that is not positive and
finite is rejected ([Validation and errors](#validation-and-errors)).

<a id="solid-harmonic-transformation"></a>
## Solid-harmonic transformation

For each $\ell \le 6$ the coefficients of
[`GBS-EQ-013`](../formulation/basis/gaussian-basis.md#gbs-eq-013) are formed
exactly: the sums of [`GBS-EQ-009`](../formulation/basis/gaussian-basis.md#gbs-eq-009)
over $t$, $u$, $k$ are collected per monomial as rational numbers in
`std::int64_t` numerator and denominator, reduced by their greatest common
divisor after each addition. The constant
$(\mathcal N^{\mathrm S}_{\ell m})^2 / \mathcal C_{\mathbf a}^2$ is likewise a
reduced rational number. Hence
$\mathsf U^{(\ell)}_{\mathbf a m} = q_1 \sqrt{q_2}$ with rational $q_1$ and
$q_2 > 0$, and it is evaluated as

`U = (from_integer(n1) / from_integer(d1)) * sqrt(from_integer(n2) / from_integer(d2))`

with three roundings and one square root, so its relative error is at most
$4\varepsilon_p/(1 - 4\varepsilon_p)$, assuming a correctly rounded square
root (true for IEEE arithmetic and MPFR). Entries with $q_1 = 0$ are exactly
zero. Exact rational arithmetic in `std::int64_t` cannot overflow for
$\ell \le 6$ (largest magnitude 5280 after reduction; intermediates before
reduction below $2^{40}$); every operation checks overflow anyway and reports
`internal_error`. The matrices are computed once per run and scalar type, and
reused for every shell of the same $\ell$.

The transformation of integral blocks, [`GBS-EQ-016`](../formulation/basis/gaussian-basis.md#gbs-eq-016)
and [`GBS-EQ-017`](../formulation/basis/gaussian-basis.md#gbs-eq-017), is
performed by `integrals` ([`integrals.md`](integrals.md#evaluation-order)).

<a id="basis-set-data"></a>
## Basis-set data

<a id="source-and-format"></a>
### Source and format

Basis-set data comes from the Basis Set Exchange (owner decision 4; rules in
[`SOURCE_INDEPENDENCE.md`](../../SOURCE_INDEPENDENCE.md), "Basis Set Data").
It is retrieved in the program-neutral JSON format of the Basis Set Exchange,
one file per basis set with all elements the Basis Set Exchange provides for
it, and stored byte for byte as retrieved. MahoQC reads this format directly;
it is not converted into a MahoQC format, so the stored file is both the
record of what was retrieved and the data MahoQC uses. The numbers of the
format are JSON strings holding decimal text, which `io` keeps exactly.

The format is specified by the schema and the format documentation of the
Basis Set Exchange. Reading them as an interface specification is authorized
in [`SOURCE_INDEPENDENCE.md`](../../SOURCE_INDEPENDENCE.md) ("Interface
Specifications Maintained as Source", owner decision of 2026-12-09), with the
same limits as for QCSchema: only the schema and the format documentation are
read, never other code of the Basis Set Exchange, and the version consulted is
recorded in the provenance record. MahoQC relies on the following members
only. Their names and meaning are checked against that schema and
documentation when the first file is retrieved
([What is confirmed at import](#what-the-owner-must-confirm)); until then they
are a design assumption:

| Member | Use |
| --- | --- |
| `name`, `version` | Recorded in the provenance record and in the output |
| `elements` | Map from the atomic number, as a decimal string, to the data of the element |
| `elements.<Z>.electron_shells` | List of entries; each has `angular_momentum` (list of integers), `exponents` (list of decimal strings), and `coefficients` (list of columns, each a list of decimal strings) |
| `elements.<Z>.electron_shells[i].function_type` | Recorded per shell in the output, `results.basis.shells[].function_type` ([`integrals.md`](integrals.md#the-executable-mahoqc-integrals)); not used for the computation, because the input chooses Cartesian or solid-harmonic functions |
| `elements.<Z>.ecp_potentials`, `ecp_electrons` | If present for an element of the molecule: `unsupported` (no effective core potentials in M2) |
| `elements.<Z>.references` | Copied into the provenance record at import, not read at run time |

Members not listed are ignored. In particular, any statement of the data about
normalization does not change how MahoQC reads the coefficients: they refer
to normalized primitives ([`GBS-AS-001`](../formulation/basis/gaussian-basis.md#gbs-as-001)).

The file is not a MahoQC document, and the keys of `elements` (atomic numbers)
do not follow the key grammar of the JSON profile
([`input-output-schema.md`](input-output-schema.md#json-profile)). It is
therefore parsed by `io::parse_json` with `io::JsonKeys::any_string`, which
accepts any string as a key; every other rule of the profile applies, including
that a key occurs once per object, and a file that violates one is malformed
data. The numbers of the format are JSON strings; a JSON number in their place
is accepted with its text. (Clarified in implementation, M2 part A: the design
did not say how a file whose keys are atomic numbers passes the strict reader
of `io`.)

<a id="location"></a>
### Location

```text
modules/basis/data/bse/
  README.md                       list of basis sets, terms, how to add one
  index.json                      MahoQC name -> file name
  <file>.json                     the retrieved file, unchanged
  <file>.provenance.json          the provenance record
```

`index.json` maps the MahoQC name of a basis set, its Basis Set Exchange name
in lower case (`sto-3g`, `6-31g`, `cc-pvdz`), to a plain file name in the
sense of [`side-car-format.md`](side-car-format.md#names-and-location). The
input names a basis set by this name, compared exactly after the input text is
converted to lower case in ASCII. A name containing `*` or `+` is mapped to a
file name with `_st` and `_pl` in their place, recorded in the index; the
mapping is not computed at run time.

The data files are embedded into the `basis` library at build time: CMake
generates a source file that holds the bytes of each listed file and its
SHA-256, after checking the SHA-256 against the provenance record; a mismatch
fails the configuration. At run time no data file is opened, so a result
cannot depend on a file outside the build, and the bytes used are the bytes
recorded. (Decision taken in drafting.)

The generation is [`MahoqcBasisData.cmake`](../../cmake/MahoqcBasisData.cmake);
besides the SHA-256 it checks that the record names the basis set and the file
of the index, and it takes `bse_name` and `bse_version` from the record into
the generated table, so that no record is read at run time. Until the first
import, `index.json` is the empty object and a build has no basis set.
(Clarified in implementation, M2 part A.)

### Provenance record

One JSON document per basis set, following the conditions of
[`SOURCE_INDEPENDENCE.md`](../../SOURCE_INDEPENDENCE.md) ("Basis Set Data"):

```json
{
  "schema": { "name": "mahoqc-basis-provenance", "version": 1 },
  "name": "cc-pvdz",
  "bse_name": "cc-pVDZ",
  "bse_version": "...",
  "retrieved": "YYYY-MM-DD",
  "retrieval_url": "...",
  "file": "cc-pvdz.json",
  "sha256": "...",
  "format": { "name": "...", "version": "...", "specification": "...", "specification_version": "..." },
  "publications": [ { "citation": "...", "doi": "..." } ],
  "terms": { "statement": "...", "source": "...", "checked": "YYYY-MM-DD", "checked_by": "..." }
}
```

- `bse_version` is the version of the data as stated by the Basis Set
  Exchange; `format` is what the file states about its own format, together
  with the schema or format documentation consulted for it and its version.
- `publications` lists the publications the Basis Set Exchange cites for the
  basis set. A DOI is recorded only after it has been verified, as for the
  bibliography ([`references/README.md`](../references/README.md)); otherwise
  it is omitted.
- `terms` records the redistribution terms that apply to the data, where they
  were read, and when and by whom they were checked. A basis set whose terms
  are unclear is not committed.

A test checks every record against its file (SHA-256, name, version) and that
every file named in `index.json` has a record ([`basis.md`](../verification/basis.md#data-files)).

### Import procedure

1. Read the terms of the Basis Set Exchange and of the basis set; stop if
   redistribution is not clearly permitted; otherwise record them for the
   provenance record ([What is confirmed at import](#what-the-owner-must-confirm)).
2. Retrieve the basis set in the program-neutral JSON format, all elements.
3. Store the file unchanged; compute its SHA-256.
4. Write the provenance record and the index entry.
5. Run the data tests: the file parses, every entry has the structure above,
   every exponent is positive, every column has a nonzero coefficient, every
   angular momentum is at most `max_angular_momentum` or the basis set is
   documented as only partly usable.
6. Commit the data, its record, and the index in one commit that changes no
   code.

The first basis sets are STO-3G, 6-31G, and cc-pVDZ (owner decision 4). No
data is retrieved in the documentation stage of M2.

<a id="what-the-owner-must-confirm"></a>
### What is confirmed at import

The redistribution terms are checked at import and recorded in the provenance
record of each basis set (owner decision of 2026-12-09). Before a data file is
committed, the importer confirms and records:

1. The license or terms of use under which the Basis Set Exchange
   distributes its data, and that they permit redistribution in the MahoQC
   repository under the MahoQC license.
2. Whether the basis set carries terms of its own, where they were read, and
   that they permit the same.
3. The name and version of the program-neutral JSON format, and the version of
   the schema and format documentation consulted
   ([Source and format](#source-and-format)), against which the table of
   members is checked.
4. What the format documentation states about the normalization to which the
   coefficients refer, compared with
   [`GBS-AS-001`](../formulation/basis/gaussian-basis.md#gbs-as-001).

Two drafting decisions still need the owner before the first import:

5. That storing the file unchanged and reading it directly, rather than
   converting it to a MahoQC format, is acceptable. This settles whether
   MahoQC reads the Basis Set Exchange format directly, a question left open
   when the use of Basis Set Exchange data was first decided.
   **Decided by the owner on 2026-12-09: each file is stored unchanged and
   read directly in the Basis Set Exchange format.** Also decided by the
   owner on 2026-12-09, on the terms of the data: the Basis Set Exchange
   states the BSD 3-Clause license for its project and code and no separate
   terms for the data. The license text and copyright notice of the Basis Set
   Exchange are stored with the files, each file has its provenance record
   (with the Basis Set Exchange paper and the original publications of the
   basis set), and only the basis sets MahoQC uses are imported.
6. That data is embedded at build time rather than read from a data directory
   at run time. **Decided by the owner on 2026-12-09: the basis-set data are
   external files read at run time, not embedded at build time.** The
   embedding described under [Location](#location) is therefore replaced in
   part C of the implementation of M2: the data directory, how it is found,
   the check of each file's SHA-256 against its provenance record when it is
   read, and the record of the file and its SHA-256 in the output's
   provenance are specified there before the first import.

## The `basis` section of the input

The section is specified with the executable in
[`integrals.md`](integrals.md#input-document). `basis` reads and checks it;
`io` only checks that it is an object
([`input-output-schema.md`](input-output-schema.md), "Input document").

<a id="validation-and-errors"></a>
## Validation and errors

`make_basis_set` checks in this order and throws at the first violation:
the form of the section; then the shells, nucleus by nucleus in input order
and shell by shell in order; then the normalization of each shell. Every
error is a `mahoqc::Error` with the kinds of
[`runtime-model.md`](runtime-model.md#errors) and the locations of
[`input-output-schema.md`](input-output-schema.md#errors). `<name>` and
`<symbol>` are quoted through `io::visible_text`; `i`, `s`, `g` are positions
from 0.

| Condition | Kind | Location | Message |
| --- | --- | --- | --- |
| Neither or both of `name` and `shells` | `invalid_input` | `basis` | `The basis section must give either "name" or "shells"` |
| Unknown key in the section or in a shell | `invalid_input` | the key | as for every unknown key |
| `functions` not one of the three values | `invalid_input` | `basis.functions` | `"functions" must be "cartesian", "spherical", or "both"` |
| Unknown basis-set name | `invalid_input` | `basis.name` | `"<name>" is not a basis set of this build; available: <list>` |
| Element without data in the basis set | `invalid_input` | `basis.name` | `The basis set "<name>" has no functions for <symbol> (atoms[i])` |
| Effective core potential for an element of the molecule | `unsupported` | `basis.name` | `The basis set "<name>" uses an effective core potential for <symbol>; effective core potentials are not supported` |
| Angular momentum above 6 | `unsupported` | `basis.name`, or `basis.shells[s].angular_momentum` | `Angular momentum <l> is not supported; the largest supported is 6` |
| Inline shell: `atom` outside $0, \ldots, N_{\mathrm{nuc}} - 1$ | `invalid_input` | `basis.shells[s].atom` | `Atom index <i> does not exist; the system has <n> atoms` |
| Inline shells not in nondecreasing atom order | `invalid_input` | `basis.shells[s].atom` | `Shells must be listed in nondecreasing order of "atom"` |
| Inline shell: empty lists, or lists of different lengths | `invalid_input` | `basis.shells[s]` | `"exponents" and "coefficients" must be nonempty lists of equal length` |
| Exponent not positive (inline) | `invalid_input` | `basis.shells[s].exponents[g]` | `An exponent must be positive` |
| All coefficients zero (inline) | `invalid_input` | `basis.shells[s].coefficients` | `A shell needs at least one nonzero coefficient` |
| Normalization sum not positive or not finite | `invalid_input` | `basis.shells[s]`, or `basis.name` | `The contracted function of shell <s> has no positive norm in <type>` |
| Data entry malformed (embedded data) | `internal_error` | `null` | `Basis-set data "<name>" is malformed: <detail>` |

The data tests exclude malformed data before a build is used, so the last row
reports a defect of MahoQC.

Clarified in implementation (M2 part A), where the table leaves details open:

- `read_basis_input` checks the form, in this order: the section is an
  object; no unknown key; exactly one of `name` and `shells`; `functions`
  (any value that is not one of the three strings, including a value that is
  not a string, gives the row above); `name` is a string; `shells` is an array
  whose elements are objects with no unknown key and the members `atom`,
  `angular_momentum` (integers), `exponents`, and `coefficients` (arrays of
  decimal numbers, given as numbers or strings). Missing members and values
  of the wrong JSON type give the messages of `io`. A negative
  `angular_momentum` is a form error: `invalid_input` at
  `basis.shells[s].angular_momentum`, message
  `"angular_momentum" must be a nonnegative integer`.
- `make_basis_set` checks each inline shell in the order atom index, atom
  order, angular momentum, the two lists, then each exponent in order (not
  positive, decided on the decimal text, then its conversion to `Real`), then
  that a coefficient is nonzero, then the conversion of the nonzero
  coefficients in order; a conversion error is located at the element, for
  example `basis.shells[s].exponents[g]`.
- For a named basis set it checks, nucleus by nucleus: that the element has
  data (an element absent from `elements`, or present without
  `electron_shells` or with an empty list, gives "has no functions"); the
  effective core potential; then each entry in order: its structure,
  that every exponent text is positive and every column has a nonzero
  coefficient (all malformed data), and then the angular momenta
  (`unsupported`); then the conversion of the numbers, whose errors are
  located at `basis.name`. A non-positive exponent or a column of zeros in the
  embedded data is malformed data (`internal_error`), not `invalid_input` as
  for inline shells, because the data tests exclude it.
- In the message of an unknown name, `<list>` is the MahoQC names of the build
  in the order of `index.json`, separated by `, `, or `none` when the build
  has no basis set. `<name>` is the name as given in the input. In the
  message of malformed data, `<name>` is the MahoQC name and `<detail>` names
  the member, for example `elements.8.electron_shells[2]: exponent 0 is not
  positive`.

A decimal exponent or coefficient outside the range
of the working type is rejected by `core` as for every decimal datum
([`scalar-types.md`](scalar-types.md#decimal-data)); a positive exponent that
rounds to zero is such an error.

<a id="precision"></a>
## Precision

With a correctly rounded square root and $\pi$ correct to $\varepsilon_p$,
the evaluation above gives, to first order in $\varepsilon_p$:

- $\mathcal N_{\ell}(\xi)$ with relative error at most $(\ell + 8)\varepsilon_p$;
- $\mathcal C_{\mathbf a}$ with relative error at most $2\varepsilon_p$, and
  $\mathsf U^{(\ell)}_{\mathbf a m}$ with $4\varepsilon_p$;
- the sum of [`GBS-EQ-007`](../formulation/basis/gaussian-basis.md#gbs-eq-007)
  with an absolute error of at most $(N_{\mathrm{prim}}^2 + \ell + 6) \varepsilon_p$ times
  $\sum_{g,g'} \lvert D_g D_{g'} \rvert \rho_{gg'}^{\ell + 3/2}$, which is the
  value itself when all coefficients have one sign; with coefficients of both
  signs the relative error is this bound divided by the sum, a condition number
  the data tests report for every shell of the imported data.

These errors enter every integral of the shell as a common factor and are
part of the error budget of [`integrals.md`](integrals.md#precision).

## Tests

Module tests run for every enabled real type, in the plain and the hostile
environment ([`../verification/README.md`](../verification/README.md#hostile-environment)).
Their oracles are in [`basis.md`](../verification/basis.md).

## Deferred

- Slater-type functions (M5); effective core potentials; ghost centers and
  basis functions not centered on a nucleus
  ([`GBS-AS-005`](../formulation/basis/gaussian-basis.md#gbs-as-005)).
- Angular momenta above 6 ([Limits](#limits)).
- Basis sets given as a file named in the input; only embedded data and inline
  shells are accepted.
- Per-element or per-atom choice of different basis sets.

<a id="decisions-made-in-drafting"></a>
## Decisions made in drafting

These go beyond the owner's decisions of 2026-12-08 and are open to reversal.

| Topic | Decision | Alternative not taken |
| --- | --- | --- |
| Largest $\ell$ in the implementation | 6, the verified range; above it `unsupported` (confirmed, owner decision 4 of 2026-12-09) | Any $\ell$, unverified above 6 |
| Dependency on `system` | `basis` depends on `system` (same layer, listed here) | Positions and charges passed as plain arrays |
| Data format | The Basis Set Exchange JSON, stored unchanged and read directly | Conversion to a MahoQC format at import |
| Data at run time | Embedded into the library at build time, checksum checked at configure | A data directory read at run time |
| Names | Lower-case Basis Set Exchange names, index file for the file names | File names derived from names at run time |
| Zero coefficients | Primitives with zero coefficient text are omitted from that shell | Keep them, at extra cost |
| Inline shells | Accepted in the input (`basis.shells`), in nondecreasing atom order | Data files only; automatic sorting by atom |
| Function choice | Input option `functions`, default `both`; the data's `function_type` is recorded in the output but not used | Taking Cartesian or spherical from the data |
| Solid-harmonic coefficients | Exact rational arithmetic, one square root per entry | Recurrences in floating point |
