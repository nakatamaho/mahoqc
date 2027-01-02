# The `basis` module

Status: Accepted by the owner on 2026-12-11 with milestone M2. The `basis`
module, the data directory, and the import tool implement it, and it is
normative.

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

- reads the Gaussian basis-set data imported from the Basis Set Exchange
  (embedded at build time in part A; read from the data directory at run time
  from part C, [Basis-set data](#basis-set-data)) and the `basis` section of
  an input document;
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

Slater functions, which [`architecture.md`](architecture.md) also assigns to
`basis`, were added in M14, part B ([Slater functions](#slater-functions)).

The library depends on `core`, `io` (the JSON value of the `basis` section and
of the basis-set data, SHA-256, and `io::visible_text` for messages), and `system` (the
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
detail, but the contracts may not. (Updated on 2026-12-10 for part C: the
sketch shows the interface after part C; the notes below record how it
came about.)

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
};

// The parsed `basis` section (see integrals.md, "Input document").
struct BasisInput { /* name or inline shells as decimal text, function kind, locations */ };
BasisInput read_basis_input(const io::JsonValue& section);

// Where the data directory comes from, and the data-use record (part C;
// see "Finding the data directory" and "Output record").
struct DataLocation; struct DataUse;

// Builds the basis of a molecule; for a named basis set reads it from the
// data directory and records the directory and the verified file in `use`,
// also when it throws. Throws mahoqc::Error as listed under "Validation and
// errors" and "Reading a basis set".
template <RealScalar Real>
BasisSet<Real> make_basis_set(const system::Molecule<Real>& molecule, const BasisInput& input,
                              const DataLocation& location, DataUse& use);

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
- Clarified in implementation (M2 part A; the data part superseded by
  part C, below): the interface is split over the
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
- Planned for part C, and made in part C (adopted by the owner on
  2026-12-10; the data-use record approved by the owner on 2026-12-10):
  the embedded data and
  `embedded_basis_sets()` are removed. `basis` gains a description of where
  the data directory comes from, filled by the executable (the value of
  `MAHOQC_BASIS_DATA_DIR`, if set, the path of the executable, if known, and
  the relative data path configured for the executable), a function that
  applies the rule of
  [Finding the data directory](#finding-the-data-directory) to it without
  reading the environment, and a reader of one basis set from a directory
  ([Reading a basis set](#reading-a-basis-set)). `make_basis_set` takes the
  description and a data-use record owned by the caller, opens the directory
  only for a named basis set, and fills the record with the directory used
  and each verified file for the [Output record](#output-record), also when
  it throws; the record replaces `data_provenance()`. The exact signatures
  are fixed in part C.
- Clarified in implementation (M2 part C): the embedded data,
  `embedded_basis_sets()`, `find_basis_set`, `parse_basis_set_data`,
  `check_basis_set_data`, `BasisSetProvenance`, and `data_provenance()` are
  removed. The header `data_directory.hpp` declares `DataLocation` (the value
  of `MAHOQC_BASIS_DATA_DIR` if set, the path read from `/proc/self/exe` if
  it could be read, and the relative data path), `DataDirectory` (path and
  `DataDirectorySource`), `DataFileUse` (an entry of `provenance.data_files`),
  `DataUse` (the data-use record: the optional directory and the list of
  files), `find_data_directory(location)` (the rule, without the
  environment or the file system), `read_data_file(path, limit)` (Reading a
  file), and `read_basis_set(directory, input_name, use)` (steps 1 to 6,
  returning a `BasisSetFile`: the names, the SHA-256, and the parsed file).
  `make_basis_set(molecule, input, location, use)` determines the directory
  only for a named basis set, stores it in `use` before step 1, reads the set,
  and builds the basis; `detail::make_basis_set(molecule, input, data)`
  performs step 7 and the normalization from a `BasisSetFile` already read
  (null for inline shells), so that the tests can supply data without a
  directory. `element_shells(set, input_name, Z, atom)` in `basis_data.hpp`
  checks each entry in the order of step 7. The executable reads the
  environment variable and `/proc/self/exe` and receives the relative data
  path as the compile definition `MAHOQC_RELATIVE_DATA_PATH`.
- Clarified in implementation (M5 part C):
  `make_basis_set_from_data(molecule, input, data)` is the public form of
  `detail::make_basis_set` for a caller that reads a basis set once with
  `read_basis_set` and builds the basis at several geometries
  (`mahoqc-optimize`); `data` is null for inline shells. The tests may call
  either form.

<a id="slater-functions"></a>
## Slater functions

M14, part B. The header
[`slater.hpp`](../../modules/basis/include/mahoqc/basis/slater.hpp) has nothing
to do with `BasisSet`, the data directory or the input. Its user is the `nddo`
module ([`nddo.md`](nddo.md)), by way of the
[overlap integrals](integrals.md#slater-overlap).

| Name | Content |
| --- | --- |
| `SlaterShell<Real>` | $n$, $\ell$ (0 or 1) and $\zeta$ in bohr$^{-1}$; no center |
| `check_slater_shell` | [STO-AS-001](../formulation/nddo/slater-overlap.md#sto-as-001): `invalid_input` for quantum numbers that do not exist or an exponent that is not positive and finite; `unsupported` for $\ell>1$ and for $n$ above `max_principal_quantum_number`, 6 |
| `slater_functions` | The $2\ell+1$ values of [`STO-EQ-001`](../formulation/nddo/slater-overlap.md#sto-eq-001) with [`STO-EQ-002`](../formulation/nddo/slater-overlap.md#sto-eq-002) at a point; the order of p is $x,y,z$ |

With $t=2\zeta r$ the radial part is $(2\zeta)^{3/2}t^{n-1}e^{-t/2}/\sqrt{(2n)!}$.
The whole product, with the angular factor, is formed as a
[scaled number](scalar-types.md#scaled-numbers), so that normalization,
exponential and $t$ may leave the range of the type where the value does not.
A value below the range is zero, one above it a `numerical_failure`. From
$\zeta r=2^{40}$ on the value is zero in every type. The relative error grows with
$\zeta r$, since this product is rounded: about $32\varepsilon$ at 110.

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

Status of this section: design for part C of the M2 implementation, written
before implementation (2026-12-10), amended after its review on the same day.
It carries out the owner's decisions 5 and 6 of 2026-12-09
([What the owner must confirm](#what-the-owner-must-confirm)): the data are
external files read at run time, each file is stored unchanged and read
directly in the format of the Basis Set Exchange, the license text and
copyright notice of the Basis Set Exchange are stored with the files, each
file has a provenance record, and only the basis sets that are used are
imported. It replaces the build-time embedding of part A
(`cmake/MahoqcBasisData.cmake`), which part C removed.

The choices proposed in the first draft were adopted by the owner on
2026-12-10, as amended by the owner's answers to the other questions
([Owner decisions of 2026-12-10](#owner-decisions-of-2026-12-10)); they are
no longer marked. The choices of the first draft that were not marked as
proposals and the details added to answer the review, marked as proposals
until then, were approved by the owner on 2026-12-10 as well, and the
output-schema version was confirmed on the same day. Each is listed in
[Decisions made in drafting](#decisions-made-in-drafting).

<a id="source-and-format"></a>
### Source and format

Basis-set data comes from the Basis Set Exchange (owner decision 4; rules in
[`SOURCE_INDEPENDENCE.md`](../../SOURCE_INDEPENDENCE.md), "Basis Set Data";
the Basis Set Exchange is described in
[Pritchard et al. (2019)](../references/bibliography.md#pritchard-2019)).
It is retrieved in the program-neutral JSON format of the Basis Set Exchange,
one file per basis set, and stored byte for byte as retrieved. MahoQC reads
this format directly; it is not converted into a MahoQC format, so the stored
file is both the record of what was retrieved and the data MahoQC uses. The
numbers of the format are JSON strings holding decimal text, which `io` keeps
exactly.

The format is specified by the schema and the format documentation of the
Basis Set Exchange. Reading them as an interface specification is authorized
in [`SOURCE_INDEPENDENCE.md`](../../SOURCE_INDEPENDENCE.md) ("Interface
Specifications Maintained as Source", owner decision of 2026-12-09), with the
same limits as for QCSchema: only the schema and the format documentation are
read, never other code of the Basis Set Exchange.

Consulted on 2026-12-10 for this section:

| Document | Version | SHA-256 of the copy read |
| --- | --- | --- |
| `basis_set_exchange/schema/complete-schema.json` (schema of a complete basis-set file, `"version": "0.1"`) | commit `4adaf1372c7101620ca1a9f3130be9ae97fb8f30` of the repository `MolSSI-BSE/basis_set_exchange` | `022991ed0c8c9c53f15683d5468c83072977bf9486d01a3cc75572f50c839422` |
| `basis_set_exchange/schema/common-definitions.json` (the shell, potential, and reference definitions it refers to) | same commit | `3a33d095f43ea1e8662c7a386c0caaf766fd1119bf1eec062f9e33a503990cb9` |
| `basis_set_exchange/schema/references-schema.json` (schema of reference records, `"version": "0.1"`) | same commit | `4efe52245da58e530da124cc9da80273311fa77665640e89bc7b21b917aa0fca` |
| Library documentation, pages "Basis Set Exchange - Library", "Quickstart and Basic Usage", and "REST API Reference", at `https://molssi-bse.github.io/basis_set_exchange/` | as published on 2026-12-10 (the pages state no version) | not recorded (web pages) |

The page "Quickstart and Basic Usage" documents the programming interface of
the Python library, not the format; only its section "Versioning", which
explains the version numbers of a basis set, was used. The developer pages of
the documentation (readers, writers, programming interface) were not read.

Besides the three schema files, the following parts of the repository
`MolSSI-BSE/basis_set_exchange` were read on 2026-12-10; no other part was
read, and none of them is code:

- the file `LICENSE` at the commit above, to store it with the data as owner
  decision 5 requires and to record its copyright notice and SHA-256
  ([License and notice](#license-and-notice));
- the listing of the directory `basis_set_exchange/schema/` returned by the
  GitHub programming interface (file names only), to find the schema files;
- the list of commits of that directory (commit identifiers and dates only),
  to pin the commit of the files read.

[`SOURCE_INDEPENDENCE.md`](../../SOURCE_INDEPENDENCE.md) ("Interface
Specifications Maintained as Source") states that no other part of the
repository may be read, so these reads go beyond the literal authorization
of the schema and the format documentation. They are disclosed here rather
than left out of the record. **Confirmed by the owner on 2026-12-10:
reading the license file is covered by decision 5** (which requires the
license text to be stored), together with the directory listing read to
identify the authorized files; the commit list (commit ids and dates only)
served the same purpose.

A retrieval of STO-3G, 6-31G, 6-31G\*, and cc-pVDZ for hydrogen and oxygen
from the programming interface of the Basis Set Exchange web service (data,
not the repository), made on 2026-12-10 only to check the members below
against real output and not stored, gave files of schema type `complete`,
schema version `0.1`, with the members of the schema.

A file of the schema type `complete` has the top-level members
`molssi_bse_schema`, `name`, `names`, `version`, `description`,
`revision_date`, `revision_description`, `family`, `tags`, `role`,
`auxiliaries`, `function_types`, and `elements`. MahoQC reads only the
following; every other member, at any level, is ignored:

| Member | Accepted values | Use |
| --- | --- | --- |
| `molssi_bse_schema.schema_type` | `"complete"` | Checked |
| `molssi_bse_schema.schema_version` | `"0.1"`, the version consulted; any other version is `unsupported` until its schema is read and this table is checked against it (owner decision Q9 of 2026-12-10) | Checked |
| `name`, `version` | Strings | Must equal `bse.name` and `bse.version` of the provenance record; written to the output |
| `elements` | Object; a key is the atomic number as a decimal string | The data of the element of atomic number $Z$ is `elements."<Z>"`, with `<Z>` written without leading zeros. Keys of elements not in the molecule are not examined |
| `elements.<Z>.electron_shells` | Array of shell entries | Absent or empty: the element has no functions |
| `elements.<Z>.electron_shells[i].function_type` | `"gto"`, `"gto_spherical"`, `"gto_cartesian"`; `"sto"` is `unsupported` | Recorded per shell in the output, `results.basis.shells[].function_type` ([`integrals.md`](integrals.md#the-executable-mahoqc-integrals)); not used for the computation, because the input chooses Cartesian or solid-harmonic functions |
| `elements.<Z>.electron_shells[i].angular_momentum` | Nonempty array of nonnegative integers | Shells, [Shells from basis-set data](#shells-from-basis-set-data) |
| `elements.<Z>.electron_shells[i].exponents` | Nonempty array of decimal strings | Exponents $\xi_g$ |
| `elements.<Z>.electron_shells[i].coefficients` | Nonempty array of columns, each an array of decimal strings of the length of `exponents` | Coefficients $D_g$ |
| `elements.<Z>.ecp_potentials`, `elements.<Z>.ecp_electrons` | Presence only | For an element of the molecule: `unsupported` (no effective core potentials in M2) |

The schema calls `region` and `references` of an entry and an element
required; MahoQC does not read them. The element references are resolved at
import from the reference file of the basis set
([Provenance record](#provenance-record)). The schema and the documentation
pages read state nothing about the normalization to which the coefficients
refer. MahoQC reads them as coefficients of normalized primitives, by owner
decision 3 and [`GBS-AS-001`](../formulation/basis/gaussian-basis.md#gbs-as-001)
(owner decision Q8 of 2026-12-10); any statement of the data about
normalization does not change this. As supporting evidence, the import tool
reports for every shell the normalization sum of
[`GBS-EQ-007`](../formulation/basis/gaussian-basis.md#gbs-eq-007) as a
diagnostic ([Import procedure](#import-procedure)).

The file is not a MahoQC document, and the keys of `elements` (atomic numbers)
do not follow the key grammar of the JSON profile
([`input-output-schema.md`](input-output-schema.md#json-profile)). It is
therefore parsed by `io::parse_json` with `io::JsonKeys::any_string`, which
accepts any string as a key; every other rule of the profile applies, including
that a key occurs once per object, and a file that violates one is malformed
data. The numbers of the format are JSON strings; a JSON number in their place
is accepted with its text. (Clarified in implementation, M2 part A.)

<a id="location"></a>
<a id="data-directory"></a>
### Data directory

The data of all basis sets is one directory, the *data directory*. Its
contents are the same in the source tree, the build tree, and an installed
tree:

```text
<data directory>/
  README.md                       notice: origin, license, list of basis sets, how to add one
  BSE-LICENSE.txt                 license text and copyright notice of the Basis Set Exchange, unchanged
  index.json                      MahoQC name -> data file name
  <stem>.json                     data file as retrieved, unchanged
  <stem>.references.json          reference file as retrieved, unchanged
  <stem>.provenance.json          provenance record, written by MahoQC
```

The names `README.md` and `BSE-LICENSE.txt` were approved by the owner on
2026-12-10; storing the
reference file `<stem>.references.json` is part of provenance record version
2, adopted on 2026-12-10.

| Tree | Data directory | Executables |
| --- | --- | --- |
| Source | `modules/basis/data/bse/` | — |
| Build | `<build>/<datadir>/mahoqc/basis/bse/`, a copy of the source directory made by the build | `<build>/<bindir>/` (the executables `mahoqc-system` and `mahoqc-integrals`; test programs stay in their module directories) |
| Installed | `<prefix>/<datadir>/mahoqc/basis/bse/` | `<prefix>/<bindir>/` |

`<bindir>` and `<datadir>` are `CMAKE_INSTALL_BINDIR` and
`CMAKE_INSTALL_DATADIR` of CMake's `GNUInstallDirs`, by default `bin` and
`share`. The source directory is the only one under version control. No data
byte is compiled into a program. The build tree has the layout of an
installed tree, so that one rule finds the directory in both
([Finding the data directory](#finding-the-data-directory)).

**Copies.** The build-tree directory is a mirror of the source
directory: whenever a file of the source directory is added, removed, or
changed, the build removes the build-tree directory and copies the source
directory into it again, so that a file deleted from the source does not
survive in the build tree (the configure step lists the source directory with
`CONFIGURE_DEPENDS`, so that an added or removed file reconfigures). The
install rule likewise removes `<prefix>/<datadir>/mahoqc/basis/bse/` before
copying the directory, so that an earlier installation leaves no file behind.

**Relative path.** The *relative data path* is the path from the
executable directory to the data directory, computed once at configure time
from `CMAKE_INSTALL_BINDIR` and `CMAKE_INSTALL_DATADIR` (with CMake's
`file(RELATIVE_PATH)`) and followed by `mahoqc/basis/bse`; with the defaults
it is `../share/mahoqc/basis/bse`. It is the configured value, not a fixed
text, that [Finding the data directory](#finding-the-data-directory) uses. It
enters the program as a compile definition of the executables (not of the
`basis` library), and each executable passes it to `basis` with the other
inputs of the rule. Configuration fails, with a message naming the variable,
when `CMAKE_INSTALL_BINDIR` or `CMAKE_INSTALL_DATADIR` is absolute or has a
component `..`, because the installed tree could then not be moved as a
whole. The check, with the check of `BUILD_SHARED_LIBS` below, is a CMake
function in its own module that also returns the relative data path, so that
it can be tested in script mode (`cmake -P`) without configuring the project
([`basis.md`](../verification/basis.md#data-directory-and-reading)).

**Static libraries.** The MahoQC libraries are static, as today,
so that an executable does not depend on finding MahoQC libraries when the
installed tree is moved. Configuration with `BUILD_SHARED_LIBS` set to a true
value fails with a message; shared MahoQC libraries, which would need RPATHs
relative to the executable, are not supported in part C.

**Line ends.** The data files, the reference files, and the
license file are marked `-text` in `.gitattributes` so that Git never changes
their line ends, which would change their SHA-256.

<a id="names-and-files"></a>
#### Names and files

The MahoQC name of a basis set is the `name` member of its data file (the
Basis Set Exchange's canonical name) in lower case in ASCII: `sto-3g`,
`6-31g`, `6-31g*`, `cc-pvdz`. The input names a basis set by this name,
compared exactly after the input text is converted to lower case in ASCII.

The *stem* of the file names is the MahoQC name with `*` replaced by `_st` and
`+` by `_pl`; it must then be a plain file name in the sense of
[`side-car-format.md`](side-car-format.md#names-and-location), and stems of
different basis sets must differ. A name with any other character outside the
lower-case letters, digits, `-`, `_`, and `.` (for example `(`, `)`, `,`) is
refused by the import tool until this convention is extended. For example,
the stem of `6-31g*` is `6-31g_st`.

`index.json` is an object whose keys are the MahoQC names and whose values are
the data file names `<stem>.json`, in increasing byte order of the keys. The
program does not compute the stem; it takes the file name from the index and
derives the names of the other two files by replacing the final `.json` with
`.references.json` and `.provenance.json`. Because the keys are lower case and
the file names distinct, a name selects at most one file; an index that breaks
this is malformed ([Reading a basis set](#reading-a-basis-set)).

<a id="license-and-notice"></a>
#### License and notice

`BSE-LICENSE.txt` is the file `LICENSE` of the repository
`MolSSI-BSE/basis_set_exchange` at a stated commit, unchanged: the BSD
3-Clause license text with the copyright notice of the Basis Set Exchange.
`README.md`, written by MahoQC, is the notice that accompanies the data:

- that the files `<stem>.json` and `<stem>.references.json` come from the
  Basis Set Exchange, unchanged, and are distributed under the terms of
  `BSE-LICENSE.txt`;
- the citation of the Basis Set Exchange,
  [Pritchard et al. (2019)](../references/bibliography.md#pritchard-2019),
  and that the publications of each basis set are listed in its provenance
  record;
- the source URL, commit, retrieval date, and SHA-256 of `BSE-LICENSE.txt`;
- the list of basis sets: MahoQC name, version, elements, provenance record;
- every element for which the Basis Set Exchange cites a program rather than a
  publication, with that citation as given and without a DOI; for 6-31G these
  are He and Ne, which cite Gaussian 09, Revision E.01 (owner decision Q7 of
  2026-12-10);
- how a basis set is added ([Import procedure](#import-procedure)).

On 2026-12-10 the file `LICENSE` at commit
`4adaf1372c7101620ca1a9f3130be9ae97fb8f30` begins with the line
`Copyright (c) 2020 The Molecular Sciences Software Institute, Virginia Tech`
and has the SHA-256
`14b5a1c21a9e0966e295b9e3d66c0cee9475ffe5931e74d063c3713e2ae9a496`; the
importer records the commit and SHA-256 of the copy actually stored. The
license and notice are installed with the data.

<a id="provenance-record"></a>
### Provenance record

One JSON document per basis set, `<stem>.provenance.json`, written by the
import tool. It is a MahoQC document: UTF-8, the JSON profile with its key
grammar ([`input-output-schema.md`](input-output-schema.md#json-profile)). It
satisfies the conditions of [`SOURCE_INDEPENDENCE.md`](../../SOURCE_INDEPENDENCE.md)
("Basis Set Data"). Version 2 replaces version 1 of part A, whose members
were flat. The members and their grouping were adopted on 2026-12-10; the
members `retrieval.method`, `retrieval.obtained`, and the name
`doi_verified_on` were added in answer to the review and approved by the
owner on 2026-12-10:

```json
{
  "schema": { "name": "mahoqc-basis-provenance", "version": 2 },
  "name": "sto-3g",
  "file": "sto-3g.json",
  "sha256": "<64 lower-case hexadecimal digits>",
  "bse": {
    "name": "STO-3G",
    "version": "1",
    "revision_date": "2018-06-19",
    "revision_description": "...",
    "role": "orbital",
    "elements": ["1", "2", "..."],
    "ecp_elements": []
  },
  "retrieval": {
    "method": "bse_api",
    "url": "https://www.basissetexchange.org/api/basis/sto-3g/format/json/?version=1",
    "obtained": null,
    "date": "YYYY-MM-DD",
    "by": "...",
    "tool": "tools/import-basis-set.py",
    "tool_revision": "<commit>"
  },
  "references": {
    "file": "sto-3g.references.json",
    "sha256": "...",
    "url": "https://www.basissetexchange.org/api/references/sto-3g/format/json/?version=1"
  },
  "format": {
    "schema_type": "complete",
    "schema_version": "0.1",
    "specification": "schema and format documentation of the Basis Set Exchange",
    "specification_revision": "<commit of the schema files consulted>"
  },
  "publications": [
    { "key": "pritchard2019", "role": "basis_set_exchange", "citation": "...", "doi": "10.1021/acs.jcim.9b00725", "doi_verified_on": "YYYY-MM-DD" },
    { "key": "...", "role": "basis_set", "elements": ["1"], "description": "...", "citation": "...", "doi": "...", "doi_verified_on": "YYYY-MM-DD" }
  ],
  "terms": {
    "license_file": "BSE-LICENSE.txt",
    "license_sha256": "...",
    "statement": "...",
    "source": "...",
    "checked": "YYYY-MM-DD",
    "checked_by": "..."
  }
}
```

Every member shown is required, except `doi` and `doi_verified_on`, which
are present together or not at all; no other member is allowed.

- `name` is the MahoQC name (the key in `index.json`), `file` the data file
  name (the value in `index.json`), and `sha256` the SHA-256
  ([FIPS 180-4](../references/bibliography.md#fips-180-4)) of the bytes of
  the data file, in lower-case hexadecimal.
- `bse` copies, from the data file, `name`, `version`, `revision_date`,
  `revision_description`, and `role`; `elements` lists the keys of
  `elements` in increasing numerical order, and `ecp_elements` those of them
  with an effective core potential. `version` is the version imported; the
  version is thus pinned per basis set (owner decision Q5 of 2026-12-10).
- `retrieval.method` is `bse_api` for a retrieval by the tool from the
  programming interface of the Basis Set Exchange, and `file` for files
  copied with `--from-file`. For `bse_api`, `url` is the exact URL requested
  and answered (no redirect is followed, [Network rules](#network-rules)) and
  `obtained` is `null`; for `file`, `url` is `null` and `obtained` is the
  importer's statement of how the files were obtained from the Basis Set
  Exchange. `references.url` follows `retrieval.url`. `date` is the date of
  the retrieval, `by` who imported the set, `tool` the tool, and
  `tool_revision` the commit of the repository from which the tool ran; the
  tool refuses to run when `tools/import-basis-set.py` differs from that
  commit (uncommitted changes), so that the revision identifies the tool
  exactly.
- `references` describes the reference file stored with the data file: the
  reference list of the Basis Set Exchange for the same basis set and
  version, in its JSON format, unchanged.
- `format` states what the data file says about its own format and the
  commit of the schema files consulted for it
  ([Source and format](#source-and-format)).
- `publications` lists first the publication of the Basis Set Exchange
  (`role` `basis_set_exchange`), then every reference of the reference file
  (`role` `basis_set`), with its key in the reference file, the elements it
  is cited for, the reference description of the Basis Set Exchange, and a
  citation. `doi` and `doi_verified_on` (the date of the verification) are
  present together and only for a DOI verified against the registration
  record of the DOI ([`references/README.md`](../references/README.md)); a
  reference without a verified DOI, such as a program citation, keeps its
  citation without `doi`.
- **Citation text.** The citation is built from the reference
  entry as given, without correction: the authors in the order of the entry,
  separated by `, `; then `, ` and the title; then `, ` and the journal, the
  volume, and the pages, separated by spaces; then the year in parentheses;
  then a final `.`. A part that the entry does not have is left out with its
  separator; the tool never adds information that the entry does not hold.
  For an entry that is not a journal article (for example a program), the
  parts it has are used in the same order, followed by its note, if any.
- `terms` records the license file and its SHA-256, the statement of the
  terms that apply to the data, where they were read, and when and by whom
  they were checked. A basis set whose terms are unclear is not committed.

The run-time reader uses only `schema`, `name`, `file`, `sha256`,
`bse.name`, and `bse.version` ([Reading a basis set](#reading-a-basis-set));
the data tests check every member ([`basis.md`](../verification/basis.md#data-files)).

<a id="finding-the-data-directory"></a>
### Finding the data directory

The data directory is needed only when the input names a basis set
(`basis.name`); a calculation with inline shells neither looks for it nor
fails when it is missing. The directory is then determined by the first of
these two rules that applies, and only by it:

1. If the environment variable `MAHOQC_BASIS_DATA_DIR` is set, its value is
   the data directory. The value must be a nonempty absolute path.
2. Otherwise the data directory is the relative data path
   ([Data directory](#data-directory)), by default
   `../share/mahoqc/basis/bse`, appended to the directory that holds the
   running executable. This is the data directory of the build tree for an
   executable of the build tree, and of the installed tree for an installed
   executable.

**Location of the executable.** The executable reads the symbolic
link `/proc/self/exe` with `readlink` and takes the path as the kernel gives
it, without resolving it further. The location is *unknown* when `readlink`
fails, when the result is not an absolute path, or when it ends in
` (deleted)` (the form the kernel gives for an executable whose file was
removed or replaced while it runs). The executable directory is the path
up to its last `/`; the data directory is that directory followed by `/` and
the relative data path, without normalization of `..`.

There is no fallback: when the directory chosen does not exist, the run fails
and no other location is tried. The reasons:

- One run reads one directory, decided before any file is opened, so the data
  used cannot change because a directory appeared or disappeared elsewhere.
  In particular an installed program never reads the source or build tree,
  and an executable of the build tree never reads an installed tree.
- Rule 2 needs no absolute path fixed at build time, so the installed tree
  can be moved as a whole, and it gives the build tree and the installed tree
  the same behavior; tests run the executable of the build tree without
  setting anything.
- Rule 1 serves tests with fixture directories and users who keep the data
  elsewhere. It must be absolute so that its meaning does not depend on the
  current directory, which for an input file differs from the input
  directory.
- The input document has no setting for the directory. A path in the input
  would make an input depend on the machine, and the echo of the input in the
  output would then differ between installations although the numbers do
  not. The output identifies the data by name and SHA-256
  ([Output record](#output-record)); where it was found is recorded in the
  `run` record.

The program never opens more than the directory chosen. The executable reads
`MAHOQC_BASIS_DATA_DIR` and `/proc/self/exe`, and passes both, with the
relative data path, to `basis`, which applies the rule; library code of
`basis` does not read the environment, so the rule is tested without
changing the environment of the test process. A failure of either source of
the location is an error, listed with the other errors under
[Reading a basis set](#reading-a-basis-set). The location cannot be
ambiguous: rule 1 and rule 2 never apply together, and the index maps a name
to at most one file.

**Tests and the regression harness.** Because
`MAHOQC_BASIS_DATA_DIR` is an input outside the input document, a value set
in a developer's environment must not reach tests or regression runs:

- every CTest test is registered with the property
  `ENVIRONMENT_MODIFICATION` `MAHOQC_BASIS_DATA_DIR=unset:`, except the tests
  that set the variable themselves, which use `MAHOQC_BASIS_DATA_DIR=set:<path>`;
- the regression harness removes `MAHOQC_BASIS_DATA_DIR` from the environment
  of every case run, so that the executable of the build tree reads the data
  directory of the build tree (rule 2), the copy of the committed source
  directory. It does not set the variable to another directory, and the
  self references it writes are therefore always produced from the committed
  data, as `provenance.data_files` of each reference records.

<a id="reading-a-basis-set"></a>
### Reading a basis set

When the input names a basis set, `make_basis_set` reads it in this order
and stops at the first violation. Only the named
basis set is read; other entries of the index are checked for form only,
and their files are not opened.

1. **Directory.** Determine the data directory
   ([Finding the data directory](#finding-the-data-directory)) and record it
   ([Output record](#output-record)); it must exist and be a directory after
   symbolic links are followed.
2. **Index.** Read `index.json` and parse it with `io::JsonKeys::any_string`
   (the names contain `-`). It must be an object; every key must be
   nonempty and contain no upper-case ASCII letter; every value must be a
   plain file name ending in `.json`, but not in `.references.json` or
   `.provenance.json`; no two values may be equal.
3. **Name.** Convert `basis.name` to lower case in ASCII and look it up.
4. **Provenance record.** Read `<stem>.provenance.json` and parse it under
   the full JSON profile. `schema` must be `mahoqc-basis-provenance` version
   2; `name` must equal the key and `file` the value of the index entry;
   `sha256` must be 64 lower-case hexadecimal digits; `bse.name` and
   `bse.version` must be strings. Other members are not read here.
5. **Integrity.** Read the data file whole, compute the SHA-256 of the bytes
   read, and compare it with `sha256` of the record. The bytes compared are
   the bytes then parsed; the file is not opened a second time. When they
   agree, the file is recorded ([Output record](#output-record)).
6. **Format.** Parse the bytes with `io::JsonKeys::any_string` and check, in
   this order: `molssi_bse_schema.schema_type`, then
   `molssi_bse_schema.schema_version`, then that `name` and `version` equal
   `bse.name` and `bse.version` of the record, then that `elements` is an
   object.
7. **Elements.** Nucleus by nucleus in input order, the checks of part A
   ([Validation and errors](#validation-and-errors)): element present with
   shells, effective core potential, then each entry: structure, function
   type, exponents and coefficients, angular momentum, conversion.

The reference file and the license file are not read at run time.

**Reading a file.** `index.json`, the provenance record, and the
data file are each read by one function that opens the path (following
symbolic links) without blocking (`O_RDONLY | O_NONBLOCK | O_CLOEXEC`),
checks with `fstat` on the open descriptor that it is a regular file, checks
its size against the limit, and then reads at most the limit plus one byte;
reading more than the limit is an error even if the file grew after
`fstat`. Opening without blocking prevents a FIFO from stopping the run; the
check on the descriptor, not on the path, means the file checked is the file
read. The limits are 1 MiB ($2^{20}$ bytes) for `index.json` and a
provenance record, and 64 MiB ($2^{26}$ bytes) for a data file. The import
tool applies the same limit, so that a committed file is never refused for
its size.

Errors, in addition to those of [Validation and errors](#validation-and-errors).
The location is `basis.name`, the input item that required the data. `<path>`
is the path of the directory or file concerned, formed as the directory path
followed by the file name, and quoted through `io::visible_text`; `<source>` is
`from MAHOQC_BASIS_DATA_DIR` or `next to the executable`:

| Condition | Kind | Message |
| --- | --- | --- |
| `MAHOQC_BASIS_DATA_DIR` set but empty or not an absolute path | `io_failure` | `MAHOQC_BASIS_DATA_DIR must be an absolute path to the basis-set data directory; it is "<value>"` |
| Variable not set and the location of the executable unknown | `io_failure` | `The basis-set data directory cannot be found because the location of the executable is unknown; set MAHOQC_BASIS_DATA_DIR` |
| Directory missing or not a directory | `io_failure` | `The basis-set data directory <path> (<source>) does not exist or is not a directory` |
| `index.json`, the provenance record, or the data file cannot be opened or read | `io_failure` | `Cannot read <path>: <reason>`, with the reason given by the operating system |
| `index.json`, the provenance record, or the data file is not a regular file (for example a directory or a FIFO) | `io_failure` | `Cannot read <path>: it is not a regular file` |
| `index.json`, the provenance record, or the data file is larger than its limit | `io_failure` | `Cannot read <path>: it is larger than <limit> bytes, the limit for this file` |
| Index malformed (JSON error, or a rule of step 2) | `invalid_input` | `The basis-set index <path> is malformed: <detail>` |
| Name not in the index | `invalid_input` | `"<name>" is not a basis set of the data directory <path>; available: <list>` |
| Provenance record malformed or not matching the index entry | `invalid_input` | `The provenance record <path> is malformed: <detail>` |
| SHA-256 of the data file differs from the record | `invalid_input` | `The basis-set file <path> does not match its provenance record: its SHA-256 is <actual>, the record states <recorded>` |
| Schema type not `complete`, `name` or `version` differs from the record, `elements` not an object, a JSON error, or a malformed entry | `invalid_input` | `Basis-set data "<name>" is malformed: <detail>` |
| Schema version other than `0.1` | `unsupported` | `The basis-set file <path> follows schema version "<version>"; this build reads version "0.1"` |
| Function type `sto` in an entry of an element of the molecule | `unsupported` | `The basis set "<name>" has Slater-type functions for <symbol>; they are not supported` |

`<list>` is the MahoQC names of the index in its order, separated by `, `, or
`none` for an empty index. `<detail>` names the member, as in part A, for
example `elements.8.electron_shells[2]: exponent 0 is not positive`, or, for a
JSON error, its line and column. `<limit>` is the limit in bytes as a decimal
integer.

Malformed data was an `internal_error` in part A, because the data tests
excluded it before a build could be used. A data directory read at run time
can be changed after the build and the tests, so malformed data no longer
implies a defect of MahoQC; it is `invalid_input`, the kind for a file the
input refers to ([`runtime-model.md`](runtime-model.md#errors)). The SHA-256
check comes before parsing, so a corrupted or truncated file is reported as a
mismatch, not by the JSON error it would also cause; a file whose record was
rewritten to match it is checked by parsing like any other.

Clarified in implementation (M2 part C), where the tables leave details open:

- `<detail>` of a malformed index is the JSON error with its line and column,
  or one of: `the index is not an object`; `the name "<key>" is empty or
  contains an upper-case letter`; `the file of "<key>" is not a plain file
  name ending in .json, other than .references.json and .provenance.json`;
  `the file "<file>" is named more than once`.
- `<detail>` of a malformed provenance record is the JSON error, or one of:
  `the record is not an object`;
  `"schema" must be mahoqc-basis-provenance version 2`; `"name" must be
  "<key>", the name of the index entry`; `"file" must be "<file>", the file
  of the index entry`; `"sha256" must be 64 lower-case hexadecimal digits`;
  `"bse.name" and "bse.version" must be strings`.
- `<detail>` of step 6 is one of `molssi_bse_schema.schema_type must be
  "complete"`, `"name" must be "<bse.name>", the name of the provenance
  record`, `"version" must be "<bse.version>", the version of the provenance
  record`, `"elements" must be an object` (also `the document is not an
  object` for a data file whose top-level value is not an object, and
  `"molssi_bse_schema" must be an object` and
  `molssi_bse_schema.schema_version must be a string` for a file without
  them).
- In step 7 an entry is checked in the order: its structure (the members
  and their JSON types, the lengths of the columns, the combination of
  angular momenta and columns), then its function type (`sto` is
  `unsupported`; a value other than `gto`, `gto_spherical`, `gto_cartesian`
  is malformed data, `function type "<value>" is not gto, gto_spherical,
  gto_cartesian, or sto`; an entry without the member is accepted, as in part
  A), then the positivity of the exponents and a nonzero coefficient in each
  column, then the angular momenta. The import tool refuses an entry without
  a function type (step 4 of the [Import procedure](#import-procedure)).
- `<path>` is the directory path, `/`, and the file name; a directory path
  that ends in `/` gets no second one. In `<reason>` the message of the
  operating system follows the locale of the process.

<a id="output-record"></a>
### Output record

- `provenance.data_files` ([`input-output-schema.md`](input-output-schema.md#provenance))
  lists every data file read and verified in step 5, in the order read; it is
  `[]` when none was read, for example for inline shells and for
  `mahoqc-system`. An entry for a basis set is

  ```json
  { "kind": "basis_set", "name": "sto-3g", "file": "sto-3g.json", "sha256": "...", "bse_name": "STO-3G", "bse_version": "1" }
  ```

  with the values of the provenance record and the SHA-256 computed in step 5
  (equal to the record's). A file whose check failed is not listed; the error
  message names it.
- `run.data_directory` ([`input-output-schema.md`](input-output-schema.md#provenance))
  is `{ "path": "<path>", "source": "environment" }` or `"executable"` for the
  directory used, or `null` when none was determined. It is in the `run`
  record because it may differ between installations whose data, and hence
  numbers, are identical; comparison tools ignore it. A path
  that contains bytes that are not valid UTF-8 or control characters is
  written through `io::visible_text`, as in messages; the member then shows
  the path, not its exact bytes.
- `results.basis.data` of `mahoqc-integrals` keeps its members `bse_name`,
  `bse_version`, and `sha256` ([`integrals.md`](integrals.md#the-executable-mahoqc-integrals)),
  equal to the entry of `provenance.data_files` (both kept, owner decision Q3
  of 2026-12-10).

The output thus identifies the bytes used, independently of where they were
found, and two runs with the same data in different directories give the same
document outside the `run` record.

**After a failure.** The error document carries both members as
well, filled with what was read before the failure:

- `run.data_directory` is the directory determined by the rule as soon as it
  is determined, before step 1 checks that it exists, so that the error
  document of a missing directory names it; it is `null` when no directory
  was determined: inline shells, a failure of the rule itself (invalid
  variable, location of the executable unknown), or a failure before the
  basis set is read, including a failure before the input is parsed;
- `provenance.data_files` lists every file whose SHA-256 check of step 5
  passed, also when a later check (steps 6 and 7, or a later error of the
  calculation) fails; it is `[]` when no file passed, including a failure
  before the input is parsed. A member that can be filled is never `null`.

The mechanism: the executable creates, before it parses the input, an empty
*data-use record* (a value type of `basis` holding the optional directory with
its source and the list of file entries) and passes it by reference to
`make_basis_set`, which fills it as it goes, at the two points named in steps
1 and 5. The executable writes both members from this record in the success
and in the error document. The record replaces `data_provenance()` of
`BasisSet`; `results.basis.data` is filled from the same entry.

<a id="import-procedure"></a>
### Import procedure

A basis set is imported only when MahoQC uses it, by the tool
`tools/import-basis-set.py` (Python 3, standard library only, run with
`python3 -I`), written in part C. No basis set is imported in the
documentation step of part C.

```text
python3 -I tools/import-basis-set.py --name <name> --version <n> --imported-by <who> [--data-dir <dir>] [--offline] [--proxy-from-environment]
python3 -I tools/import-basis-set.py --name <name> --version <n> --imported-by <who> --from-file <data.json> --references-from-file <references.json> --obtained <text> [--data-dir <dir>] [--offline] [--proxy-from-environment]
python3 -I tools/import-basis-set.py --license --revision <commit> --imported-by <who> [--data-dir <dir>] [--proxy-from-environment]
```

`--data-dir` defaults to `modules/basis/data/bse`. The version is always given
explicitly, never "latest", so that the retrieval can be repeated. There is no
partial import: a basis set is imported with all its elements or not at all
(owner decision Q6 of 2026-12-10; the option `--allow-partial` of the first
draft is dropped by the owner's instruction of 2026-12-10, review item M4).

1. **Terms.** Before the first import the importer confirms the terms (items
   1 and 2 of [What the owner must confirm](#what-the-owner-must-confirm)) and
   stores the license with `--license`: the tool retrieves `LICENSE` of
   `MolSSI-BSE/basis_set_exchange` at the given commit (raw file, HTTPS),
   stores it unchanged as `BSE-LICENSE.txt`, and prints its SHA-256 for
   `README.md`. The tool refuses a basis-set import while `BSE-LICENSE.txt`
   is missing.
2. **Name.** The tool forms the MahoQC name and stem
   ([Names and files](#names-and-files)) and refuses a name already in the
   index, a stem already used, and a name it cannot map. A basis set is
   replaced only by removing it and importing it again, in one commit that
   states why.
3. **Retrieve or copy.** By default the tool requests from the Basis Set
   Exchange the data file `/api/basis/<name>/format/json/?version=<n>` and
   the reference file `/api/references/<name>/format/json/?version=<n>`, for
   all elements, under the [Network rules](#network-rules), with a generic
   user agent that carries no personal data, and writes the responses into a
   new empty temporary directory. With `--from-file` it copies files that the
   importer obtained from the Basis Set Exchange in the same format;
   `--obtained` states how, for `retrieval.obtained`. Files in the input
   format of another program, or taken from files distributed with another
   program, are not accepted
   ([`SOURCE_INDEPENDENCE.md`](../../SOURCE_INDEPENDENCE.md), "Basis Set Data").
4. **Verify.** Before anything is written into the data directory, the tool
   checks the data file as the program will read it, independently of the C++
   reader: UTF-8 JSON under the profile without key grammar, parsed as stated
   under [Network rules](#network-rules); schema type `complete` and version
   `0.1`; `name` equal to the requested name ignoring case, `version` equal
   to `--version`; `role` equal to `orbital`; for every element, every entry
   has the structure of [Source and format](#source-and-format), positive
   exponents, a nonzero coefficient in every column, a function type of the
   accepted values, and angular momenta at most `max_angular_momentum`. A
   violation in any element stops the import and nothing is written; the
   elements concerned are reported. The reference file must be a JSON array
   whose reference keys include every key the data file cites. As a
   diagnostic, not a check, the tool prints for every shell the normalization
   sum of [`GBS-EQ-007`](../formulation/basis/gaussian-basis.md#gbs-eq-007)
   with the coefficients read as coefficients of normalized primitives (close
   to 1 for coefficients that refer to normalized primitives), computed in
   exact rational arithmetic from the decimal text and printed rounded; a sum
   far from 1 is reported for the importer's attention and does not stop the
   import (owner decision Q8 of 2026-12-10).
5. **Publications.** For each reference the tool builds the citation and, for
   an entry with a DOI, queries the registration record
   (`https://api.crossref.org/works/<doi>`) and compares the title (letters
   and digits, case ignored), year, volume, and first page with the entry of
   the Basis Set Exchange. On agreement it records `doi` and
   `doi_verified_on`; otherwise, or without network access (`--offline`), it
   omits the DOI and lists the reference as unverified, for the importer to
   verify by hand or leave without DOI. The year compared is the year of the
   print issue when the record gives both a print and an online date. The
   publication of the Basis Set Exchange is taken from
   [the bibliography](../references/bibliography.md#pritchard-2019).
6. **Write.** The tool moves the two retrieved files unchanged into the data
   directory, computes their SHA-256, writes the provenance record, and
   inserts the index entry in key order.
7. **Check.** It runs [`check-basis-data.py`](../../tools/check-basis-data.py)
   on the data directory and prints the line for the list in `README.md`.
8. **Source fidelity.** The extent of this step was set by the owner on
   2026-12-10 ([Owner decisions of 2026-12-10](#owner-decisions-of-2026-12-10)).
   - For the first four basis sets (STO-3G, 6-31G, cc-pVDZ, 6-31G\*,
     [First basis sets](#first-basis-sets)), a reviewer compares the hydrogen
     and oxygen numbers of the imported file with the tables of the original
     publications and records the result per basis set
     ([`basis.md`](../verification/basis.md#source-fidelity-of-imported-data)).
   - A later basis set relies on the pinned version of the Basis Set Exchange,
     the SHA-256 of its files in the provenance record, and the automatic
     checks of steps 4 and 7; its row is recorded as "not compared with the
     publication". A comparison with the publication is made for a later set
     only when that set is used for a published result or an acceptance
     result.
   - The publication is an independent second record of the numbers, not the
     truth. When the two disagree, neither is preferred automatically: the
     errata, revision notes, and later versions of both are examined, the
     cause found (or its absence) is recorded, and the disagreement is
     reported to the owner, who decides; the basis set is not committed until
     then.
   - The comparison checks the transcription of the numbers only. The
     stronger check of the data, the reproduction of published total energies
     computed with these basis sets, is planned for M3.
9. **Commit.** The importer adds the line to `README.md`, adds the original
   publications of the basis set to [the bibliography](../references/bibliography.md)
   (with the year of the print issue, and the online date where the
   registration record gives an earlier one), and commits the data, its
   reference file and record, the index, the README, the bibliography, and
   the source-fidelity record in one commit that changes no code. The tool
   does not commit.

Clarified in implementation (M2 part C):

- **Normalization sums (step 4).** The sum of
  [`GBS-EQ-007`](../formulation/basis/gaussian-basis.md#gbs-eq-007) involves
  $\rho_{gg'}^{\ell + 3/2}$, which is not rational. The tool forms
  $\rho_{gg'}^2 = 4\xi_g\xi_{g'}/(\xi_g + \xi_{g'})^2$ and the coefficient
  products exactly from the decimal text, takes the square roots with
  Python's `decimal` module at 60 significant digits, and prints the sum
  rounded to 12 decimals. A sum further than $10^{-3}$ from 1 is marked for
  the importer's attention; the tool also prints the smallest and largest sum.
- **Publications (step 5).** A reference cited for several groups of elements
  is listed once, in the order of first appearance in the reference file,
  with the union of its elements in increasing atomic number and its
  distinct reference descriptions joined by `; `. The comparison with the
  Crossref record requires the `DOI` member of the record to equal the DOI
  that was asked for, letter case ignored; it removes markup tags such as
  `<scp>` or `<sup>` from the Crossref title before the letters and digits
  are compared, and compares the first page with the article number of the
  record when the record has no page range. The publication of the Basis Set
  Exchange is recorded with the DOI verification date that its
  [bibliography entry](../references/bibliography.md#pritchard-2019) states,
  read by the tool at each import, not with the date of the import.
- **Unverified DOIs (step 5), approved by the owner on 2026-12-10.** A Crossref
  query that fails (a TLS error, a timeout, a status other than 200, or a
  redirect), and a Crossref record that differs, leave the DOI unverified:
  the reference is recorded without `doi`, and the import continues. The
  redirect is not followed; for example the alias `10.1002/jcc.1058.abs`
  cited for 6-31G is answered with a redirect to `10.1002/jcc.1058`. A failure
  of any other request still stops the import
  ([Network rules](#network-rules)). The tool reports each unverified DOI
  when it occurs and prints, at the end of the import, a summary of the DOIs
  not verified and of the entries without a DOI, so that the importer cannot
  miss them. This relaxes, for the Crossref queries only, the rule that a
  redirect stops the import; the owner approved this on 2026-12-10.
- **Terms.** `terms.statement` and `terms.source` are fixed texts of the
  tool that state owner decision 5 of 2026-12-09 and the file
  `BSE-LICENSE.txt`; `terms.checked` is the date of the import and
  `terms.checked_by` the value of `--imported-by`.
- **License.** `--license` refuses to overwrite an existing
  `BSE-LICENSE.txt`; to store another copy, the file is removed first.
- **Index.** The index is rewritten in the layout of the MahoQC writer (two
  spaces of indentation) with the keys in increasing byte order, through a
  temporary file in the data directory renamed over the original, with the
  mode of the original.
- **Shared code.** `check-basis-data.py` loads the URL policy, the name
  rules, the strict JSON reader, and the checks of step 4 from
  `import-basis-set.py`, so that both apply the same rules.

<a id="network-rules"></a>
#### Network rules

The rules of this subsection were added in answer to the review and approved
by the owner on 2026-12-10. The import tool is the only part of MahoQC that uses the network, and only
for the requests below. Everything it downloads is data; it is never
imported, evaluated, or executed.

- **Hosts and paths.** A URL is requested only if it passes one function of
  the tool, the *URL policy*, which parses it and accepts exactly: scheme
  `https`; no user information; no port, or port 443; a host equal, in lower
  case, to one of `www.basissetexchange.org` (paths beginning with
  `/api/basis/` or `/api/references/`), `api.crossref.org` (paths beginning
  with `/works/`), or `raw.githubusercontent.com` (only the path
  `/MolSSI-BSE/basis_set_exchange/<commit>/LICENSE`, with `<commit>` 40
  lower-case hexadecimal digits); no fragment. Host names are compared
  exactly: no IP address, no trailing dot, no other subdomain.
- **TLS.** Every connection uses `ssl.create_default_context()`, which
  verifies the certificate and the host name, unchanged. The tool has no
  option to disable verification and never creates an unverified context.
- **Redirects.** None is followed. The opener's redirect handler turns every
  redirect status (301, 302, 303, 307, 308) into a failure that reports the
  status and the target, and the import stops. After a response the tool
  checks that the URL of the response equals the URL requested;
  `retrieval.url` and `references.url` record that URL. (On 2026-12-10 the
  Basis Set Exchange answered `/api/metadata` with a 308 redirect to an
  `http://` URL and `/api/metadata/` directly; the tool requests the forms
  with the final `/`, so that no redirect is needed.)
- **Request path.** The name is inserted into the path percent-encoded with
  `urllib.parse.quote(name, safe="")`, so that `*` becomes `%2A` and `+`
  becomes `%2B`; the version is a decimal integer without sign or leading
  zeros. A DOI is inserted into the Crossref path in the same way.
- **Time and size.** Every request has a timeout of 60 s for the connection
  and for each read. A response is read up to its limit plus one byte, and a
  longer response, or a `Content-Length` above the limit, stops the import.
  The limits are 64 MiB for the data file and the reference file, as at run
  time, and 1 MiB for `LICENSE` and a Crossref record.
- **Proxies.** `python3 -I` does not ignore the proxy variables of the
  environment (`https_proxy`, `HTTPS_PROXY`, `all_proxy`, `no_proxy`), so the
  tool states its own rule: by default it ignores them (the opener has an
  empty proxy handler) and connects directly. With `--proxy-from-environment`
  it uses the `https_proxy` or `HTTPS_PROXY` variable for an HTTPS tunnel, so
  that TLS is still verified end to end against the allowed host; the proxy
  used is printed, and no credential is printed.
- **File names.** The names of the files written come only from the stem of
  the validated `--name` and from the fixed names `index.json` and
  `BSE-LICENSE.txt`, never from a response header or the response URL. The
  responses are written into a new empty directory made by
  `tempfile.mkdtemp`, outside the data directory, and moved only after
  step 4.
- **Parsing.** A response is decoded as UTF-8, strictly, and parsed only by
  `json.loads` with an `object_pairs_hook` that refuses a key repeated in an
  object and a `parse_constant` that refuses `NaN`, `Infinity`, and
  `-Infinity`. The content type stated by the server is not trusted.

The URL policy, the redirect handler, the construction of the request path,
and the TLS context are separate functions of the tool, tested without the
network ([`basis.md`](../verification/basis.md#data-directory-and-reading)).

<a id="what-the-owner-must-confirm"></a>
### What the owner must confirm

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
   members is checked. (Done for schema version `0.1` on 2026-12-10; repeated
   if a file states another version.)
4. What the format documentation states about the normalization to which the
   coefficients refer, compared with
   [`GBS-AS-001`](../formulation/basis/gaussian-basis.md#gbs-as-001). (The
   schema and the pages read on 2026-12-10 state nothing about it. **Decided
   by the owner on 2026-12-10 (Q8):** the coefficients are read by owner
   decision 3 and `GBS-AS-001`, and the import tool reports the normalization
   sum of `GBS-EQ-007` per shell as a diagnostic, not a failure.)

Two drafting decisions were settled by the owner before the first import:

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
   embedding of part A is therefore replaced in part C by the
   [Data directory](#data-directory), [Finding the data directory](#finding-the-data-directory),
   [Reading a basis set](#reading-a-basis-set) with the check of each file's
   SHA-256 against its provenance record, and the [Output record](#output-record).

Decided by the owner on 2026-12-10, after the review:

7. Reading the file `LICENSE` of the Basis Set Exchange repository is covered
   by decision 5, together with the directory listing read to identify the
   schema files ([Source and format](#source-and-format)).
8. The output-schema version is `mahoqc-output` version 2 (Q2 below).
9. The choices of the first draft that were not marked as proposals and the
   details added in answer to the review, which were marked as proposals
   until the acceptance review of M2: **approved by the owner on
   2026-12-10**, all twelve rows of the last table of
   [Decisions made in drafting](#decisions-made-in-drafting); none is
   pending.

<a id="owner-decisions-of-2026-12-10"></a>
#### Owner decisions of 2026-12-10

The owner answered the questions of the first draft of this section on
2026-12-10:

- **Q1 (the proposed choices):** adopted, as amended by the answers below and
  by the fixes of the review of the same day.
- **Q2 (output-schema version):** superseded by the review. The repository's
  own rule ([`input-output-schema.md`](input-output-schema.md#schema-identification))
  requires a new version, because a document without the new members is
  rejected under the new definition: `mahoqc-output` version 2, with
  `tools/migrate-schema.py` adding `"data_files": []` to `provenance` and
  `"data_directory": null` to `run`. **Confirmed by the owner on
  2026-12-10.**
- **Q3 (identification in the output):** keep both `results.basis.data` and
  `provenance.data_files`.
- **Q4 (first basis sets):** STO-3G, 6-31G, cc-pVDZ (owner decision 4 of
  2026-12-09, which already named them) and 6-31G\*.
- **Q5 (version):** the latest version of the Basis Set Exchange, version 1
  for each of the four on 2026-12-10, pinned per basis set in its provenance
  record (`bse.version`).
- **Q6 (elements):** all elements of a basis set, in one file.
- **Q7 (6-31G He and Ne):** recorded with the program citation of the Basis
  Set Exchange as it is (Gaussian 09, Revision E.01), without a DOI, and
  noted in the `README.md` of the data directory.
- **Q8 (coefficient normalization):** by owner decision 3 and
  [`GBS-AS-001`](../formulation/basis/gaussian-basis.md#gbs-as-001); the
  import tool reports the normalization sum of
  [`GBS-EQ-007`](../formulation/basis/gaussian-basis.md#gbs-eq-007) per shell
  as a diagnostic, not a failure.
- **Q9 (schema version of the data):** exactly `"0.1"`; any other version is
  `unsupported`.
- **6-31G\* Li, Be, and B:** the program citation (Gaussian 09, Revision
  E.01) that the Basis Set Exchange gives for Li, Be, and B of 6-31G\*,
  together with their publications, is recorded as given, like He and Ne
  under Q7 (approved by the owner on 2026-12-10, after the import).
- **Extent of the source-fidelity comparison (step 8 of the
  [import procedure](#import-procedure)), decided after the import:** option
  B. The original publications are compared, for H and O, only for the
  first four basis sets; later sets rely on the pinned version, the SHA-256,
  and the automatic checks, and are recorded "not compared with the
  publication", with a comparison only for a set used for a published or
  acceptance result. The publication is an independent second record, not
  the truth: on disagreement neither side is preferred automatically. The
  stronger check, the reproduction of published total energies with these
  basis sets, is planned for M3.
- **cc-pVDZ, oxygen $p$ exponent:** the difference between the data file
  (0.2753) and Dunning (1989) (0.2754) is unresolved; cc-pVDZ version 1 is
  committed unchanged
  ([`basis.md`](../verification/basis.md#source-fidelity-of-imported-data)).
- **binary32 and heavy-atom basis sets:** the refusal in binary32 of
  heavy-atom basis sets at the prefactor cofactor is the specification (the
  owner's option 1), and regression cases check the refusal
  ([`integrals.md`](integrals.md#range-of-the-scalar-type), "Range";
  [verification plan](../verification/integrals.md#regression-cases-and-samples)).

<a id="first-basis-sets"></a>
### First basis sets

Part C imports first STO-3G, 6-31G, cc-pVDZ, and 6-31G\*, version 1, with all
elements (owner decisions Q4 to Q6 of 2026-12-10). The first three are needed
by the planned regression cases
([`integrals.md`](../verification/integrals.md#regression-cases-and-samples));
6-31G\* adds $d$ shells with `function_type` `gto_cartesian`. The facts below
were read from the metadata of the Basis Set Exchange (`/api/metadata/`),
from the retrieval for H and O described under
[Source and format](#source-and-format), and from the reference lists of
STO-3G, 6-31G, and cc-pVDZ for H to Ne
(`/api/references/<name>/format/json/`), all of the latest version, on
2026-12-10; none of these files was stored.

| Basis set | Version imported (revision description of the Basis Set Exchange); earlier version | H to Ne | What it exercises | Publications cited for H to Ne |
| --- | --- | --- | --- | --- |
| STO-3G (needed by `integrals-h2-sto3g`, `integrals-water-sto3g`) | 1 ("Data from Gaussian09", 2018); 0 (original Basis Set Exchange data, 2007) | All | Entries with angular momenta $(0, 1)$ and two columns | Hehre, Stewart, Pople (1969), DOI `10.1063/1.1672392`, all ten elements; Hehre, Ditchfield, Stewart, Pople (1970), DOI `10.1063/1.1673374`, also for He, Li, Be, B, Ne |
| 6-31G (needed by `integrals-water-631g`) | 1 ("Data from Gaussian 09/GAMESS", 2018); 0 (original data, 2008) | All | $(0, 1)$ entries; six-primitive core | Ditchfield, Hehre, Pople (1971), DOI `10.1063/1.1674902`, H; Dill, Pople (1975), DOI `10.1063/1.430801`, Li and B; Binkley, Pople (1977), DOI `10.1063/1.433929`, Be; Hehre, Ditchfield, Pople (1972), DOI `10.1063/1.1677527`, C to F; for He and Ne only a program citation (Gaussian 09, Revision E.01), without a publication (decision Q7) |
| cc-pVDZ (needed by `integrals-water-ccpvdz`) | 1 ("Data from ccRepo/Grant Hill", 2018); 0 (original data, 2011) | All | General contractions (one exponent list, several columns); $d$ shells with `function_type` `gto_spherical` | Dunning (1989), DOI `10.1063/1.456153`, H and B to Ne; Woon, Dunning (1994), DOI `10.1063/1.466439`, He; Prascher et al. (2011), DOI `10.1007/s00214-010-0764-0`, Li and Be |
| 6-31G\* | 1 ("Data from Gaussian 09/GAMESS", 2018); 0 (2015) | All | $d$ shells with `function_type` `gto_cartesian` | Retrieved at import (2026-12-10): the publications of 6-31G for the same elements, and Hariharan, Pople (1973), DOI `10.1007/bf00533485`, for the polarization functions of C to F; for He and Ne only the program citation Gaussian 09, Revision E.01, and for Li, Be, and B that program citation together with their publications. The program citation for Li, Be, and B goes beyond decision Q7, which names He and Ne of 6-31G; recorded as given, approved by the owner on 2026-12-10 |

Every DOI in the table was compared on 2026-12-10 with its Crossref record
(title, year, volume, pages); all agree. Years are those of the print issue;
for Prascher et al. the Crossref record gives the online date 2010-05-28 and
the print issue 2011-01, and the bibliography entry added at import states
both. The DOI of the Basis Set Exchange publication,
`10.1021/acs.jcim.9b00725`, was verified in the same way
([bibliography](../references/bibliography.md#pritchard-2019)).

The revision descriptions of version 1 of STO-3G and 6-31G state that their
numbers were taken from the data of other programs. Retrieving them from the
Basis Set Exchange satisfies [`SOURCE_INDEPENDENCE.md`](../../SOURCE_INDEPENDENCE.md)
("Basis Set Data") as written, and the owner chose version 1 (Q5). The
original publication of each set is an independent second record of the
numbers, not the truth (step 8): the hydrogen and oxygen numbers of these four
sets were compared with its tables at import ([`basis.md`](../verification/basis.md#source-fidelity-of-imported-data);
step 8 of the [import procedure](#import-procedure)).
cc-pVTZ, a candidate of the first draft, is not imported.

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
| Unknown basis-set name | `invalid_input` | `basis.name` | `"<name>" is not a basis set of the data directory <path>; available: <list>` ([Reading a basis set](#reading-a-basis-set); part A had `"<name>" is not a basis set of this build; available: <list>`) |
| Element without data in the basis set | `invalid_input` | `basis.name` | `The basis set "<name>" has no functions for <symbol> (atoms[i])` |
| Effective core potential for an element of the molecule | `unsupported` | `basis.name` | `The basis set "<name>" uses an effective core potential for <symbol>; effective core potentials are not supported` |
| Angular momentum above 6 | `unsupported` | `basis.name`, or `basis.shells[s].angular_momentum` | `Angular momentum <l> is not supported; the largest supported is 6` |
| Inline shell: `atom` outside $0, \ldots, N_{\mathrm{nuc}} - 1$ | `invalid_input` | `basis.shells[s].atom` | `Atom index <i> does not exist; the system has <n> atoms` |
| Inline shells not in nondecreasing atom order | `invalid_input` | `basis.shells[s].atom` | `Shells must be listed in nondecreasing order of "atom"` |
| Inline shell: empty lists, or lists of different lengths | `invalid_input` | `basis.shells[s]` | `"exponents" and "coefficients" must be nonempty lists of equal length` |
| Exponent not positive (inline) | `invalid_input` | `basis.shells[s].exponents[g]` | `An exponent must be positive` |
| All coefficients zero (inline) | `invalid_input` | `basis.shells[s].coefficients` | `A shell needs at least one nonzero coefficient` |
| Normalization sum not positive or not finite | `invalid_input` | `basis.shells[s]`, or `basis.name` | `The contracted function of shell <s> has no positive norm in <type>` |
| Data entry malformed | `invalid_input` | `basis.name` | `Basis-set data "<name>" is malformed: <detail>` ([Reading a basis set](#reading-a-basis-set); in part A, with embedded data, `internal_error` at `null`) |

In part A the data tests excluded malformed embedded data before a build was
used, so the last row reported a defect of MahoQC as `internal_error`. Part C
reads the data at run time, reports malformed data as `invalid_input`, and
adds the errors of the data directory, the index, the provenance record, and
the SHA-256 check, listed under [Reading a basis set](#reading-a-basis-set),
which come before the checks of the elements.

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
  data is malformed data, not an error of an inline shell (in part A
  `internal_error`, because the data tests excluded it from the embedded
  data; from part C `invalid_input` at `basis.name`).
- In the message of an unknown name, `<list>` is the MahoQC names of the data
  directory in the order of `index.json` (in part A, of the build), separated
  by `, `, or `none` when there is no basis set. `<name>` is the name as given
  in the input. In the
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

<a id="changes-to-other-documents"></a>
## Changes to other documents for part C

Made with this design (2026-12-10):
[`input-output-schema.md`](input-output-schema.md#provenance)
(`provenance.data_files`, `run.data_directory`, `mahoqc-output` version 2,
confirmed by the owner on 2026-12-10, and the qualified reproducibility
statement), [`integrals.md`](integrals.md#range-of-the-scalar-type) (the
refusal of heavy-atom basis sets in binary32 as the specification),
[`basis.md`](../verification/basis.md#data-directory-and-reading) and
[`integrals.md`](../verification/integrals.md#regression-cases-and-samples)
of verification (the tests, the source-fidelity record of imported data, and
the regression cases of the refusal), and the
[derivation map](../provenance/derivation-map.md).

To be made in the implementation of part C, each with its tests (made in
the implementation of part C, 2026-12-10, except the extension of the
regression harness by expected error documents, which was designed and made
afterwards on 2026-12-10 and approved by the owner on 2026-12-10:
[Expected errors](regression-harness.md#expected-errors); see
[`integrals.md`](../verification/integrals.md#heavy-atom-regression-case) of
verification):

| Document | Change |
| --- | --- |
| [`runtime-model.md`](runtime-model.md#executables) | The environment variable `MAHOQC_BASIS_DATA_DIR`, the data directory found through the relative data path next to the executable, and the data-use record written to success and error documents |
| [`architecture.md`](architecture.md) | The build-tree and install layout (`<bindir>`, `<datadir>/mahoqc/`), the mirroring copy and the install rules, the refusal of absolute or `..` install directories and of shared MahoQC libraries |
| [`integrals.md`](integrals.md#the-executable-mahoqc-integrals) | `results.basis.data` identifies the data file read, not the embedded file; the entry of `provenance.data_files` |
| [`regression-harness.md`](regression-harness.md) | The harness removes `MAHOQC_BASIS_DATA_DIR` from the environment of every case run ([Finding the data directory](#finding-the-data-directory)); the migration of `mahoqc-output` from version 1 to version 2, which adds `"data_files": []` and `"data_directory": null` and leaves every number bit-identical; a case may expect, for a stated scalar type, an error document with a stated kind, location, and quantity named in the message, and passes for that type only when the run gives it, as the regression cases of the binary32 refusal need ([`integrals.md`](../verification/integrals.md#regression-cases-and-samples)). The harness today accepts only success documents, so this extension is designed in `regression-harness.md` before it is implemented |
| [`modules/basis/data/bse/README.md`](../../modules/basis/data/bse/README.md), [`tests/fixtures/basis-data/README.md`](../../tests/fixtures/basis-data/README.md) | The data directory and its notice; the fixtures of the new tests; the stored fixture `tests/fixtures/basis-data/modified/` is removed ([`basis.md`](../verification/basis.md#data-directory-and-reading)) |
| The README files of the samples under [`samples/M000001/`](../../samples/README.md) | The path of the executable in the build tree, `<build>/bin/` |
| `cmake/MahoqcBasisData.cmake` and its tests | Removed with the embedding. The CMake variable `MAHOQC_BASIS_DATA_DIR` of its script mode disappears with it, so that no CMake variable or test argument shares the name of the environment variable |

## Tests

Module tests run for every enabled real type, in the plain and the hostile
environment ([`../verification/README.md`](../verification/README.md#hostile-environment)).
Their oracles are in [`basis.md`](../verification/basis.md).

## Deferred

- Slater functions with d symmetry (a later part of M14); effective core potentials; ghost centers and
  basis functions not centered on a nucleus
  ([`GBS-AS-005`](../formulation/basis/gaussian-basis.md#gbs-as-005)).
- Angular momenta above 6 ([Limits](#limits)). A basis set with such a shell
  for any element cannot be imported, because there is no partial import.
- Basis sets given as a file named in the input; only the basis sets of the
  data directory and inline shells are accepted. A data directory named in
  the input ([Finding the data directory](#finding-the-data-directory)).
- Data files of the Basis Set Exchange schema versions other than `0.1`.
- Per-element or per-atom choice of different basis sets.
- Shared MahoQC libraries ([Data directory](#data-directory)).

<a id="decisions-made-in-drafting"></a>
## Decisions made in drafting

These went beyond the owner's decisions of 2026-12-08; they were accepted
with milestone M2 on 2026-12-11.

| Topic | Decision | Alternative not taken |
| --- | --- | --- |
| Largest $\ell$ in the implementation | 6, the verified range; above it `unsupported` (confirmed, owner decision 4 of 2026-12-09) | Any $\ell$, unverified above 6 |
| Dependency on `system` | `basis` depends on `system` (same layer, listed here) | Positions and charges passed as plain arrays |
| Data format | The Basis Set Exchange JSON, stored unchanged and read directly | Conversion to a MahoQC format at import |
| Data at run time | Embedded into the library at build time, checksum checked at configure (part A; reversed by the owner on 2026-12-09, decision 6) | A data directory read at run time (part C) |
| Names | Lower-case Basis Set Exchange names, index file for the file names | File names derived from names at run time |
| Zero coefficients | Primitives with zero coefficient text are omitted from that shell | Keep them, at extra cost |
| Inline shells | Accepted in the input (`basis.shells`), in nondecreasing atom order | Data files only; automatic sorting by atom |
| Function choice | Input option `functions`, default `both`; the data's `function_type` is recorded in the output but not used | Taking Cartesian or spherical from the data |
| Solid-harmonic coefficients | Exact rational arithmetic, one square root per entry | Recurrences in floating point |

Part C, proposed on 2026-12-10 and **adopted by the owner on 2026-12-10**
(Q1, as amended by Q2 to Q9;
[Owner decisions of 2026-12-10](#owner-decisions-of-2026-12-10)):

| Topic | Decision | Alternative not taken |
| --- | --- | --- |
| Data directory layout | `<datadir>/mahoqc/basis/bse/` below the build tree and the installation prefix; executables in `<bindir>` of both; the build copies the source directory | Build tree reading the source directory directly; executables staying in `<build>/apps/<module>/` |
| Install directories | Relative path from the executable directory to the data computed at configure time; absolute install directories refused | An absolute data path compiled into the program |
| Finding the directory | `MAHOQC_BASIS_DATA_DIR` (absolute) if set, otherwise the relative data path next to the executable; no fallback | A search list tried in order (input, environment, install, build tree); an input setting |
| Malformed data | `invalid_input` at `basis.name` | `internal_error`, as for embedded data; a new error kind |
| Errors of the directory and of unreadable files | `io_failure` at `basis.name`, with the kinds and messages of [Reading a basis set](#reading-a-basis-set) | `unsupported` |
| Schema version of the data | Exactly `0.1`; another version `unsupported` (Q9) | Any version with the members of the table |
| Provenance record | Version 2, grouped members, every member required, reference file `<stem>.references.json` stored and hashed | Version 1 with flat members; references copied into the record only |
| Output | `provenance.data_files` (name, file, SHA-256) and `run.data_directory` (path, source); `results.basis.data` kept as well (Q3) | The directory path in `provenance`; one of the two file records only |
| Import | `tools/import-basis-set.py`, explicit version (version 1, Q5), all elements (Q6), Crossref check of each DOI | Manual import; latest version unpinned; selected elements |
| First basis sets | STO-3G, 6-31G, cc-pVDZ, 6-31G\* (Q4) | cc-pVTZ as well |
| Partial import | None: the option `--allow-partial` of the first draft is dropped (owner's instruction of 2026-12-10, review item M4) | A record member for unusable elements |

Part C, choices of the first draft that were not marked as proposals and
details added on 2026-12-10 in answer to the review of the first draft,
marked as proposals until then and **approved by the owner on 2026-12-10**
(item 9 of [What the owner must confirm](#what-the-owner-must-confirm)):

| Topic | Decision | Alternative not taken | Review item |
| --- | --- | --- | --- |
| File names | `README.md` and `BSE-LICENSE.txt` | Other names | L1 |
| Line ends | Data, reference, and license files `-text` in `.gitattributes` | Relying on the Git configuration of each clone | L1 |
| Reading order | Steps 1 to 7 of [Reading a basis set](#reading-a-basis-set), including that other index entries are checked for form only | Checking every index entry and file | L1 |
| Network rules | [Network rules](#network-rules): allow-list of hosts and paths, HTTPS with verification, no redirect, percent-encoded names, 60 s timeout, size limits, proxies ignored unless `--proxy-from-environment`, strict JSON, file names from `--name` only | Following redirects within one host; using the proxy variables by default | H1 |
| Tests and harness | CTest unsets `MAHOQC_BASIS_DATA_DIR` except where a test sets it; the harness removes it | The harness setting it to the build-tree directory | M2 |
| Output after a failure | The data-use record filled as reading proceeds, written to error documents ([Output record](#output-record)) | Error documents without data members; the error object carrying partial data | M3 |
| Relative data path | Computed at configure time from `GNUInstallDirs` and passed to `basis` by the executable; absolute or `..` directories refused | Fixed `bin` and `share` | M6 |
| Reading a file | Regular files only, opened without blocking and checked on the descriptor; limits 1 MiB and 64 MiB; rules for `/proc/self/exe` | Reading any path without limits | M7 |
| Copies | The build-tree data directory a mirror of the source directory; the install rule removes an earlier installed data directory | Copying over the earlier copy | L3 |
| Install check | A CMake function tested in script mode | A full reconfiguration in a test | L4 |
| Libraries | Static only; `BUILD_SHARED_LIBS` refused | Shared libraries with relative RPATHs | L5 |
| Record and output details | `retrieval.method` and `retrieval.obtained`; `doi_verified_on`; the citation text; the tool refuses to run with uncommitted changes; `run.data_directory.path` through `io::visible_text` | `retrieval.url` holding free text; recording a dirty tree | L6 |

Confirmed by the owner on 2026-12-10: `mahoqc-output` version 2
([`input-output-schema.md`](input-output-schema.md#provenance); Q2, superseded
by the review and then confirmed).
