# The `system` module

Status: Accepted by the owner on 2026-12-08 with milestone M1. The module and
`mahoqc-system` implement it, and it is normative.

This document maps the formulation
[`molecular-system.md`](../formulation/system/molecular-system.md) to the
`system` module and its executable `mahoqc-system`. It does not redefine the
mathematics. It follows [`architecture.md`](architecture.md),
[`scalar-types.md`](scalar-types.md), [`runtime-model.md`](runtime-model.md),
and [`input-output-schema.md`](input-output-schema.md). Verification is
planned in [`system.md`](../verification/system.md).

## Responsibility and dependencies

`system` is a layer-1 module ([`architecture.md`](architecture.md), "Modules"). It

- holds the table of element symbols
  ([`GEO-DEF-001`](../formulation/system/molecular-system.md#geo-def-001));
- turns the parsed `system` section of an input document into a validated
  molecule: nuclear charges ([`GEO-EQ-001`](../formulation/system/molecular-system.md#geo-eq-001)),
  distinct positions ([`GEO-EQ-003`](../formulation/system/molecular-system.md#geo-eq-003)),
  and admissible charge and multiplicity
  ([`GEO-EQ-011`](../formulation/system/molecular-system.md#geo-eq-011));
- computes the electron counts ([`GEO-EQ-005`](../formulation/system/molecular-system.md#geo-eq-005),
  [`GEO-EQ-009`](../formulation/system/molecular-system.md#geo-eq-009),
  [`GEO-EQ-010`](../formulation/system/molecular-system.md#geo-eq-010)) and the
  nuclear repulsion energy
  ([`GEO-EQ-004`](../formulation/system/molecular-system.md#geo-eq-004)).

The library depends on `core` and `io`. It uses the public headers of `io` for
the parsed input (`io::SystemInput<Real>`) and for `io::visible_text` in error
messages. It does not depend on `linalg`.

Division of work with `io`: `io` parses the document and the XYZ file, checks
the form of every value (an element symbol is one upper-case letter optionally
followed by one lower-case letter; `charge` is an integer; `multiplicity` is an
integer of at least 1), and converts coordinates to bohr in the working scalar
type. `system` decides whether a symbol is an element, whether two nuclei
coincide, and whether the charge and multiplicity describe an admissible
electronic state.

## Scalar type

The formulation is real: positions, distances, and the energy are real
numbers. The templates of `system` are therefore over `Real`, constrained by
`mahoqc::RealScalar` (rule 7 of [`scalar-types.md`](scalar-types.md), "Rules for templated code"),
and are not instantiated for complex types. The library contains explicit
instantiations for `binary32` and `binary64`, and for `binary128` and `mpfr`
when they are enabled ([`scalar-types.md`](scalar-types.md), "Instantiation and
build").
No `double`, `float`, or floating-point literal appears in the module. Integer
quantities (atomic numbers, their products, charges, multiplicities, electron
counts) are computed in `std::int64_t` and enter real arithmetic only through
`math::from_integer<Real>`.

## Public interface

The sketch below fixes names, types, and contracts. Exact signatures may differ
in detail, but the contracts may not.

```cpp
namespace mahoqc::system {

// GEO-DEF-001. The number of elements.
inline constexpr int element_count = 118;

// The atomic number of an element symbol of GEO-DEF-001, compared exactly
// (case-sensitive), or no value when the string is not such a symbol.
std::optional<int> atomic_number(std::string_view symbol) noexcept;

// The symbol of the element with the given atomic number. Throws an Error of
// kind internal_error unless 1 <= atomic_number <= element_count.
std::string_view element_symbol(int atomic_number);

// GEO-EQ-005, GEO-EQ-009, GEO-EQ-010.
struct ElectronCounts {
    std::int64_t total = 0;  // N
    std::int64_t alpha = 0;  // N_alpha
    std::int64_t beta = 0;   // N_beta
};

// Validates GEO-EQ-011 and returns the counts. `nuclear_charge_sum` is the
// sum of the atomic numbers. Throws an Error of kind invalid_input located at
// "system.charge" or "system.multiplicity" (see "Validation and errors").
// Throws internal_error if nuclear_charge_sum < 1 or multiplicity < 1, which
// io has excluded.
ElectronCounts electron_counts(std::int64_t nuclear_charge_sum, std::int64_t charge,
                               std::int64_t multiplicity);

template <RealScalar Real> struct Nucleus {
    int atomic_number = 0;            // Z_A, 1..118
    std::array<Real, 3> position;     // R_A in bohr, components x, y, z
    std::size_t line = 0;             // line in the XYZ file, from 1; 0 for an inline geometry
};

// An admissible molecular system (molecular-system.md, "A molecular system").
// Constructed only by make_molecule, so every Molecule is admissible.
template <RealScalar Real> class Molecule {
  public:
    // In the order of the input.
    const std::vector<Nucleus<Real>>& nuclei() const noexcept;
    std::int64_t charge() const noexcept;
    std::int64_t multiplicity() const noexcept;
    const ElectronCounts& electron_counts() const noexcept;
    // The `file` member of the geometry as given; empty for an inline geometry.
    const std::string& geometry_file() const noexcept;
};

// Validates the parsed system section and builds the molecule. Throws an
// Error of kind invalid_input for an unknown element symbol, an inadmissible
// charge or multiplicity, or two coincident nuclei.
template <RealScalar Real> Molecule<Real> make_molecule(const io::SystemInput<Real>& input);

// R_AB of GEO-EQ-002, evaluated as specified under "Evaluation".
template <RealScalar Real> Real internuclear_distance(const Nucleus<Real>& a, const Nucleus<Real>& b);

// E_nuc of GEO-EQ-004, evaluated as specified under "Evaluation". Throws an
// Error of kind invalid_input, located at the offending atom or at the
// geometry, when a squared distance or the sum cannot be represented in Real
// (see "Validation and errors"); the location and message are formed from
// Molecule::geometry_file() and Nucleus::line. In binary32, first throws an
// Error of kind invalid_input at "system.geometry" when the molecule has more
// nuclei than binary32_atom_limit() ("Size limit of binary32").
template <RealScalar Real> Real nuclear_repulsion_energy(const Molecule<Real>& molecule);

// "Size limit of binary32" (size_limit.hpp). 1 / binary32_bound_denominator is
// the accuracy requirement 1e-4.
inline constexpr std::int64_t binary32_bound_denominator = 10000;
std::int64_t largest_atom_count_within_bound(long precision, std::int64_t denominator);
std::int64_t binary32_atom_limit();  // 58

} // namespace mahoqc::system
```

Notes on the interface:

- The namespace `mahoqc::system` does not collide with the C library function
  `::system`, which is declared in the global namespace; code inside
  `namespace mahoqc` that needs the latter qualifies it as `::system`.
- Positions are `std::array<Real, 3>`, the type `io::Atom<Real>` already uses,
  rather than `linalg::Vec3<Real>`, so that `system` does not depend on
  `linalg`. A later module that needs `Vec3` converts at its boundary.
- `Molecule` keeps the charge and multiplicity as given, so later modules and
  the output can report them without re-reading the input.
- The element symbol is not stored per nucleus; `element_symbol` recovers it
  from the atomic number.
- For [M4](symmetry.md), `with_positions` returns an ordered copy with new finite
  bohr coordinates and unchanged charges and counts. Check distinct positions;
  projected coordinates are not from the original XYZ file.
- `Nucleus::line` and `Molecule::geometry_file()` are copied from the new
  members of `io` ([Changes to `io`](#changes-to-io)), so that the range errors
  of `nuclear_repulsion_energy`, which occur after `make_molecule`, can name
  the atom as the other errors do.

<a id="element-table"></a>
## Element table

The 118 symbols of [`GEO-DEF-001`](../formulation/system/molecular-system.md#geo-def-001)
are held in one `constexpr` array of `std::string_view` in increasing order of
atomic number, so that the atomic number is the position in the array plus
one. No name, atomic weight, or other property is stored. The array is source
code, not a file under `data/`, because it is a short list of identifiers fixed
by the formulation and not a published parameter set.

`atomic_number` searches the array linearly and compares bytes exactly. The
cost is negligible against everything else a calculation does, and the search
needs no second data structure that could disagree with the array.

<a id="changes-to-io"></a>
## Changes to `io`

The error messages below need to say where an atom came from. `io::SystemInput`
does not carry that today. The following members are added to the public types
of `io` in M1. They do not change which inputs `io` accepts or rejects, any
message `io` writes, or any output document; they do change the public
headers of `io` and its tests.

| Change | Where | Contract | Test that `io` needs |
| --- | --- | --- | --- |
| `std::size_t element_column` in `io::XyzAtom` | [`xyz.hpp`](../../modules/io/include/mahoqc/io/xyz.hpp) and the XYZ reader | Column of the first byte of the element symbol on its line, from 1, counted as the existing coordinate columns are | XYZ files with the symbol in column 1, after leading spaces, and after leading tabs: the expected column; the coordinate columns of the same files are unchanged |
| `std::string file` in `io::Geometry<Real>` | [`input.hpp`](../../modules/io/include/mahoqc/io/input.hpp) and `read_input` | The `file` member of the geometry exactly as given in the document, or empty for an inline geometry | An input naming an XYZ file by a relative path: the member equals the text of `file`; an inline geometry: the member is empty |
| `std::size_t line` in `io::Atom<Real>` | `input.hpp`, `detail::GeometryText::AtomText`, and `read_input` | Line of the atom in the XYZ file, from 1, or 0 for an inline geometry | An XYZ file of three atoms: lines 3, 4, 5, and the same after a comment line that is empty; an inline geometry: 0 for every atom |
| `std::size_t element_column` in `io::Atom<Real>` | as for `line` | The `element_column` of the XYZ atom, or 0 for an inline geometry | The files of the first row read through `read_input`: the same columns as from the XYZ reader; an inline geometry: 0 |

The new tests run for every enabled real type, in the plain and the hostile
environment, like the other `io` tests, and are recorded in
[`io.md`](../verification/io.md#planned-additions-m1) when they exist. The
existing contexts of coordinate errors (`"file, line, column: "`) are kept as
they are; `system` forms its own messages from the new members.

<a id="validation-and-errors"></a>
## Validation and errors

`make_molecule` checks in the following order and throws at the first
violation, so that one input always gives the same error.

1. **Elements**, atom by atom in input order
   ([`GEO-DEF-001`](../formulation/system/molecular-system.md#geo-def-001)).
2. **Electron count and multiplicity**: the nuclear charge sum, then
   $N \ge 0$, then $\mathcal M - 1 \le N$, then parity
   ([`GEO-EQ-011`](../formulation/system/molecular-system.md#geo-eq-011)).
3. **Coincident nuclei**, pair by pair in the summation order defined under
   [Evaluation](#evaluation)
   ([`GEO-EQ-003`](../formulation/system/molecular-system.md#geo-eq-003)).

Two nuclei coincide when all three components of their positions compare equal
in the working scalar type (`==`, so `-0` and `+0` are equal). The test is made
on the positions after `io` has converted them to bohr; it is therefore a
property of the input together with the scalar type. Two coordinates whose
decimal texts differ can round to the same value in `binary32` but not in
`binary64`, and are then an error in the first and not in the second. The
message names the scalar type for this reason. There is no tolerance, so this
is not a threshold in the sense of [`scalar-types.md`](scalar-types.md),
and no warning is issued for short distances (owner decision 5).

`nuclear_repulsion_energy` then checks, in binary32 only, the number of nuclei
against the [size limit of binary32](#size-limit-of-binary32), before any pair
is evaluated, and detects what the scalar type cannot represent; see
[Range of the scalar type](#range-of-the-scalar-type).

Every error is a `mahoqc::Error` with the kinds of
[`runtime-model.md`](runtime-model.md#errors) and the location format of
[`input-output-schema.md`](input-output-schema.md#errors). In the messages,
`<symbol>` and `<file>` are quoted through `io::visible_text`, numbers are
decimal integers, `<type>` is the name of the scalar type, and `i`, `j` are
atom positions from 0 as in location paths, with `i < j`. For a geometry read
from an XYZ file the location is `system.geometry.file`, and the message names
the file and the line, and for an element also the column, as the errors of
`io` do for coordinates.

| Condition | Kind | Location | Message |
| --- | --- | --- | --- |
| Unknown symbol, inline geometry | `invalid_input` | `system.geometry.atoms[i].element` | `"<symbol>" is not an element symbol; the elements with atomic numbers 1 to 118 are accepted` |
| Unknown symbol, XYZ file | `invalid_input` | `system.geometry.file` | `<file>, line L, column C: "<symbol>" is not an element symbol; the elements with atomic numbers 1 to 118 are accepted` |
| $N$ outside the range of `std::int64_t` | `invalid_input` | `system.charge` | `The charge <Q> gives an electron count outside the range of a signed 64-bit integer` |
| $N < 0$ | `invalid_input` | `system.charge` | `The charge <Q> exceeds the sum of the nuclear charges, <sum>; the electron count would be <N>` |
| $\mathcal M - 1 > N$ | `invalid_input` | `system.multiplicity` | `Multiplicity <M> requires at least <M-1> electrons; the system has <N>` |
| Parity violated | `invalid_input` | `system.multiplicity` | `Multiplicity <M> is not possible with <N> electrons: the electron count and multiplicity - 1 must be both even or both odd` |
| Coincident nuclei, inline geometry | `invalid_input` | `system.geometry.atoms[j]` | `atoms[j] is at the same position as atoms[i] in <type>; two nuclei cannot coincide` |
| Coincident nuclei, XYZ file | `invalid_input` | `system.geometry.file` | `<file>, lines Lj and Li: the atoms are at the same position in <type>; two nuclei cannot coincide` |
| Squared distance below the smallest positive normal number, inline geometry | `invalid_input` | `system.geometry.atoms[j]` | `The distance between atoms[i] and atoms[j] is too small to be computed in <type>: its square is below the smallest normal number` |
| Squared distance below the smallest positive normal number, XYZ file | `invalid_input` | `system.geometry.file` | `<file>, lines Li and Lj: the distance between the atoms is too small to be computed in <type>: its square is below the smallest normal number` |
| Squared distance not finite, inline geometry | `invalid_input` | `system.geometry.atoms[j]` | `The distance between atoms[i] and atoms[j] is too large to be computed in <type>: its square is not finite` |
| Squared distance not finite, XYZ file | `invalid_input` | `system.geometry.file` | `<file>, lines Li and Lj: the distance between the atoms is too large to be computed in <type>: its square is not finite` |
| More nuclei than the [size limit of binary32](#size-limit-of-binary32), binary32 only, inline or XYZ geometry | `invalid_input` | `system.geometry` | `The geometry has <n> atoms; binary32 accepts at most 58, the largest number of atoms for which the a priori error bound of the nuclear repulsion energy is at most 1/10000; use binary64 or a wider type` |
| Running sum not finite | `invalid_input` | `system.geometry` | `The nuclear repulsion energy exceeds the range of <type>` |
| Nuclear repulsion gradient (M5): a term or accumulator not finite; see the M5 part A clarification [Nuclear repulsion gradient](gradients.md#part-a-clarifications) for the evaluation order and the checks shared with the energy | `invalid_input` | `system.geometry` | `The nuclear repulsion gradient exceeds the range of <type>` |
| A term not finite | `internal_error` | `null` | `A term of the nuclear repulsion energy is not finite although its distance is in range` |

The range errors are `invalid_input` and are located at the atom $j$ of the
pair, like the coincidence error: whether a distance can be computed is a
deterministic property of the input together with the scalar type, the same
situation as a coincidence in the working type and as the error of `io` for a
coordinate outside the range of the type in bohr, both of which are
`invalid_input` with a location. The running sum is located at
`system.geometry`, because no single atom is responsible for it. The size
limit of binary32 is `invalid_input` at `system.geometry` for the same reasons:
it is a deterministic property of the input together with the scalar type, as
the range errors are, and it concerns the whole geometry, not one atom, also
when the geometry is read from an XYZ file. In the message, `58` and `1/10000`
are formed from `binary32_atom_limit()` and `binary32_bound_denominator`. A term cannot
be infinite once its squared distance has passed the checks: then
$R_{AB} \ge \sqrt{n_{\min}}$, with $n_{\min}$ the smallest positive normal
number, and $t_{AB} \le 118^2 / \sqrt{n_{\min}}$, which is finite in every
supported type (about $1.3 \times 10^{23}$ in binary32 and
$9.3 \times 10^{157}$ in binary64, and far below the largest finite number in
`binary128` and `mpfr`). The check of the term therefore guards the code, and
its failure is an `internal_error`. `system` raises no `numerical_failure`.

The nuclear charge sum cannot overflow in practice (at most 118 per atom), but
it is computed with an overflow check; overflow is an `internal_error`.

The electron count is formed without overflow as follows: $N = \sum_A Z_A - \mathcal Q$
is computed only after checking that it lies in the range of `std::int64_t`.
Once $0 \le \mathcal M - 1 \le N$ and the parity are established, the counts
are formed as $N_{\beta} = (N - (\mathcal M - 1))/2$ and
$N_{\alpha} = N_{\beta} + (\mathcal M - 1)$, which equal
[`GEO-EQ-010`](../formulation/system/molecular-system.md#geo-eq-010) and
[`GEO-EQ-009`](../formulation/system/molecular-system.md#geo-eq-009) and whose
intermediate values never exceed $N$.

<a id="evaluation"></a>
## Evaluation

All arithmetic is in the working real type `Real`, with rounding to nearest and
without contraction into fused multiply-add
([`scalar-types.md`](scalar-types.md), "Floating-point environment"). The order of
every operation is fixed, so that a result is reproducible for a given input
and scalar type under the conditions of
[`runtime-model.md`](runtime-model.md#reproducibility). The code is serial.

**Distance** ([`GEO-EQ-002`](../formulation/system/molecular-system.md#geo-eq-002)),
for nuclei $A$ before $B$ in input order:

1. $d_k = R_{A,k} - R_{B,k}$ for $k = x, y, z$;
2. $s = (d_x d_x + d_y d_y) + d_z d_z$, in this association;
3. $R_{AB} = $ `math::sqrt(s)`.

This is the square root of the sum of squares in the scalar type, without
scaling. Its range limits are discussed below.

**Term**: $t_{AB} = c_{AB} / R_{AB}$, where $c_{AB} = Z_A Z_B$ is formed in
`std::int64_t` (at most $118^2 = 13924$, exact) and converted with
`math::from_integer<Real>`. One rounding occurs, in the division.

**Sum** ([`GEO-EQ-004`](../formulation/system/molecular-system.md#geo-eq-004)):
one accumulator, initialized to `Real(0)`, receives the terms by recursive
summation in the order

```text
for A = 0, 1, ..., n - 2:
    for B = A + 1, ..., n - 1:
        E = E + t_AB
```

where `n` is the number of atoms and indices are positions in the input. The
same pair order is used for the coincidence check. For one atom the loop is
empty and the result is `Real(0)`, written `0e+00`. No compensated or pairwise
summation is used: the error bound below is small enough for binary64 and the
wider types, and binary32 is limited to the molecules for which the bound is at
most $10^{-4}$ ([Size limit of binary32](#size-limit-of-binary32)), the
requirement set by the owner after the measurements of
[`system.md`](../verification/system.md#binary32-adequacy).

<a id="precision"></a>
## Precision

Let $p$ be the precision of `Real` and $u = 2^{-p}$ the unit roundoff, half of
MahoQC's epsilon $2^{1-p}$ ([`scalar-types.md`](scalar-types.md), "Terms"). Every
operation above is correctly rounded for all supported types: `+`, `-`, `*`,
`/`, and `sqrt` are correctly rounded in IEEE arithmetic and in MPFR. Assume no
underflow or overflow; the next section turns that assumption into checks.

**Rounding in the evaluation.** Relative to the positions as stored in `Real`,
each rounding contributes a factor $(1 + \delta)$ with $\lvert\delta\rvert \le u$.
Each component of $s$ is $d_k^2$ times $(1 + \delta)^2$ from the difference and
$(1 + \delta)$ from the square, and the two additions add at most two further
factors; because the summands are nonnegative, the computed $s$ is
$s(1 + \theta_s)$ with $\lvert\theta_s\rvert \le 5u + O(u^2)$. The square root
halves this and adds its own rounding, giving $3.5u$ for $R_{AB}$, and the
division adds one more.
The computed term is therefore $\hat t_{AB} = t_{AB}(1 + \theta_{AB})$ with
$\lvert\theta_{AB}\rvert \le 4.5u + O(u^2)$. Recursive summation of $m$ positive terms multiplies each
term by at most $m - 1$ further factors $(1 + \delta)$. With
$m = N_{\mathrm{nuc}}(N_{\mathrm{nuc}} - 1)/2$ the computed energy satisfies

$\lvert \hat E_{\mathrm{nuc}} - E_{\mathrm{nuc}} \rvert \le \left( (m + 3.5)u + O(u^2) \right) E_{\mathrm{nuc}}$,

where $E_{\mathrm{nuc}}$ is evaluated exactly from the stored positions. Because
all terms are positive the bound is relative to $E_{\mathrm{nuc}}$ itself and
there is no cancellation. A bound without the $O(u^2)$ term follows by counting each of the five
roundings inside the square root as a full factor: every term is then
multiplied by at most $m + 6$ factors $(1 + \delta)^{\pm 1}$, and the relative
error is at most $(m + 6)u / (1 - (m + 6)u)$ when $(m + 6)u < 1$. This
assumes that no component square $d_k^2$ falls below the smallest normal
number; when one does in an IEEE type, the bound is $(m + 9)u / (1 - (m + 9)u)$
(see [Range of the scalar type](#range-of-the-scalar-type)). The bound grows like $N_{\mathrm{nuc}}^2$;
rounding errors of random sign typically grow like its square root. Test
tolerances of kind `floating_point` are derived from this bound
([`system.md`](../verification/system.md#tolerances)).

**Rounding of the input.** The stored positions already differ from the
decimal input. A coordinate in bohr is rounded once when it is read; a
coordinate in angstrom is rounded when it is read, divided by the factor
`bohr_to_angstrom`, which is itself rounded, and the quotient is rounded
([`input.hpp`](../../modules/io/include/mahoqc/io/input.hpp)). Each stored
component therefore has a relative error of at most $u$ (bohr) or $3u + O(u^2)$
(angstrom); without the first-order approximation the angstrom bound is
$\gamma_3 = 3u / (1 - 3u)$. Write $\kappa = u$ for bohr and $\kappa = \gamma_3$
for angstrom. A relative perturbation
$\lvert\delta R_{A,k}\rvert \le \kappa \lvert R_{A,k}\rvert$ of every component
changes a distance by at most
$\kappa (\lVert \mathbf R_A \rVert + \lVert \mathbf R_B \rVert)$, that is, by
a relative amount of at most

$\varepsilon_{AB} = \kappa (\lVert \mathbf R_A \rVert + \lVert \mathbf R_B \rVert) / R_{AB}$.

The term $t_{AB} = Z_A Z_B / R_{AB}$ is inversely proportional to the
distance, so a distance $R_{AB}(1 + \eta)$ with $\lvert \eta \rvert \le \varepsilon_{AB}$
changes it by the factor $1/(1 + \eta)$, and its relative error from the input
is at most $\varepsilon_{AB} / (1 - \varepsilon_{AB})$, provided
$\varepsilon_{AB} < 1$. The linearized value $\varepsilon_{AB}$ is not a bound:
for a molecule far from the origin $\varepsilon_{AB}$ is not small, and for
$\varepsilon_{AB} \ge 1$ the input does not bound the term at all. The
factor $(\lVert \mathbf R_A \rVert + \lVert \mathbf R_B \rVert)/R_{AB}$ is
large when the molecule lies far from the origin compared with its
internuclear distances, because MahoQC does not move the geometry
([`input-output-schema.md`](input-output-schema.md#geometry)). This error is a
property of representing the input in `Real`, not of the summation, and is
the same for any evaluation order.

**Consequences for binary32.** With $p = 24$, $u \approx 6.0 \times 10^{-8}$.
For a molecule of 100 atoms, $m = 4950$ and the evaluation bound is about
$3 \times 10^{-4}$ relative; for 10 atoms ($m = 45$) it is about
$3 \times 10^{-6}$. The input term adds, for a molecule in angstrom 20 bohr
from the origin with 2-bohr distances, $\varepsilon_{AB} \approx 3u \cdot 20 \approx 4 \times 10^{-6}$
per term, and the same relative error to first order. Nuclear repulsion energies of molecules of a few dozen atoms are of
order $10^2$ to $10^3$ hartree, so binary32 errors of $10^{-3}$ hartree or more
are expected there. The owner's requirement for binary32 and the resulting
limit of 58 nuclei are stated under [Size limit of binary32](#size-limit-of-binary32).

For binary64 ($u \approx 1.1 \times 10^{-16}$) the same molecule of 100 atoms
has an evaluation bound of about $6 \times 10^{-13}$ relative; for `binary128`
and `mpfr` the bound is correspondingly smaller.

**Size limit of the bound.** The bound $(m + 6)u / (1 - (m + 6)u)$ exists only
while $(m + 6)u < 1$, that is, while
$N_{\mathrm{nuc}}(N_{\mathrm{nuc}} - 1) < 2(1/u - 6)$: up to 5793 atoms in
binary32 and about $1.34 \times 10^8$ ($2^{27}$) in binary64. For larger
molecules this document states no error bound. At about the same size,
$m u \approx 1$, recursive summation stagnates: a term below half the spacing of the
type at the running sum, which lies between $u \hat E/2$ and $u \hat E$, is lost,
and for terms of comparable size that happens to every term once between
$1/u$ and $2/u$ terms have been added; small terms of distant pairs are lost
earlier. The evaluation is not changed by this, and it does not raise an
error or a warning; verification measured binary32 errors of -16 % and
-31 % at about $10^4$ atoms
([`system.md`](../verification/system.md#beyond-the-a-priori-bound)). For
binary32 these sizes are excluded by the [size limit](#size-limit-of-binary32),
far below them; for binary64 and the wider types this paragraph applies as
stated.

<a id="size-limit-of-binary32"></a>
## Size limit of binary32

**Rule (owner decision of 2026-12-08).** binary32 is accepted for the nuclear
repulsion energy only while the a priori evaluation bound of
[Precision](#precision),

$\gamma_{m+6} = (m + 6)u / (1 - (m + 6)u)$, with $m = N_{\mathrm{nuc}}(N_{\mathrm{nuc}} - 1)/2$ and $u = 2^{-24}$,

is at most $10^{-4}$. A molecule of more nuclei is rejected in binary32 with the
error of [Validation and errors](#validation-and-errors) (`invalid_input` at
`system.geometry`); no value is computed. The owner chose this guaranteed bound
over a size read from the measured errors (a figure of about 1300 atoms was
considered; [`system.md`](../verification/system.md#binary32-adequacy)), because
the bound holds for every geometry and a measurement only for the geometries
measured.

**The limit.** With $k = m + 6$ and $D = 10^4$, and since $k u < 1$ follows from
the condition,

$k u / (1 - k u) \le 1/D \iff D k u \le 1 - k u \iff (D + 1) k \le 2^{p}$,

an inequality of integers. For $p = 24$, $2^{24} / 10001 = 1677.55\ldots$, so
$k \le 1677$ and $m \le 1671$: $N_{\mathrm{nuc}} = 58$ gives $m = 1653$ and
$\gamma_{m+6} = 9.89 \times 10^{-5}$; $N_{\mathrm{nuc}} = 59$ gives
$m = 1711$ and $\gamma_{m+6} = 1.02 \times 10^{-4}$. The limit is therefore 58
nuclei; 59 and more are an error in binary32. Electron counts and
`make_molecule` are not affected: the molecule is admissible, and only its
nuclear repulsion energy is refused in binary32.

**In the code.** [`size_limit.hpp`](../../modules/system/include/mahoqc/system/size_limit.hpp)
holds the requirement as `binary32_bound_denominator` $= 10^4$ and computes the
limit from the precision of binary32, `scalar_traits<Binary32>::precision()`,
by the integer inequality above (`largest_atom_count_within_bound`, bisection
on $N_{\mathrm{nuc}}$ in `std::int64_t`); the number 58 is not written in the
code. `nuclear_repulsion_energy` checks the limit first, before any pair, for
`Real` = binary32 only (`if constexpr`); the summation itself is
`detail::nuclear_repulsion_sum`, which has no limit and is called by the
binary32 adequacy test to keep measuring binary32 beyond it.

**Not a threshold.** The limit is not a threshold in the sense of
[`scalar-types.md`](scalar-types.md) ("Thresholds and tolerances"): it is not a
user input, it changes no computed value, and it is fixed by the owner's
decision and the precision of the type. It is stated in the error message;
`thresholds` stays `{}`.

**binary64 and wider types are not restricted.** The owner's rule applies to
binary32 only, and no size limit is checked for binary64, binary128, or
`mpfr`. For the record, the same requirement would be met in binary64
($p = 53$) up to 1342110 nuclei, a molecule of $9.0 \times 10^{11}$ pair terms;
in binary128 and in `mpfr` (at least 256 bits) up to more than $10^{15}$ nuclei.
The input reader accepts XYZ files of up to $10^9 - 1$ atoms, so a binary64
input above 1342110 atoms can be given; for it the bound of
[Precision](#precision) still exists up to about $1.34 \times 10^8$ atoms and
exceeds $10^{-4}$, and beyond that this document states no bound
([Size limit of the bound](#precision)). Such molecules are not restricted by
this rule.

<a id="range-of-the-scalar-type"></a>
## Range of the scalar type

The bound above assumes no underflow and no overflow. `nuclear_repulsion_energy`
checks, for each pair in summation order, with the errors of
[Validation and errors](#validation-and-errors):

- if $s$ is not finite: `invalid_input` at atom $j$;
- if $s$ is smaller than the smallest positive normal number $n_{\min}$ of
  `Real` (`scalar_traits<Real>::smallest_normal()`), including $s = 0$:
  `invalid_input` at atom $j$;
- if the term $t_{AB}$ is not finite: `internal_error` (it cannot happen);
- if the running sum is not finite: `invalid_input` at `system.geometry`.

A squared distance at or above $n_{\min}$ means that $R_{AB}$ is at least
$\sqrt{n_{\min}}$; in binary32 that is about $1.1 \times 10^{-19}$ bohr, in
binary64 about $1.5 \times 10^{-154}$ bohr. Overflow of $s$ requires
coordinate differences of about $1.8 \times 10^{19}$ bohr in binary32. Neither
limit is reached by a physical geometry; the checks exist so that no infinity
or NaN reaches the output, as [`scalar-types.md`](scalar-types.md) ("Floating-point
environment") requires. Coincident positions are rejected by `make_molecule` before this
point, so a range error here always concerns distinct positions.

**Gradual underflow of a component square.** In an IEEE type, $s \ge n_{\min}$
does not exclude component squares $d_k^2$ below $n_{\min}$: up to three
subnormal values can add up to a normal number. A component square in the
subnormal range is rounded with an absolute error of at most half the
subnormal spacing, $u \, n_{\min}$, in place of its relative error of at most
$u$. The three component squares together therefore add an absolute error of
at most $3u \, n_{\min} \le 3u \, s$, a relative excess of up to $3u$ in $s$.
To first order the computed $s$ then satisfies
$\lvert\theta_s\rvert \le 8u$, the term $\lvert\theta_{AB}\rvert \le 6u$, and
the energy $(m + 5)u$; the bound without the $O(u^2)$ term counts three more
factors and is $(m + 9)u / (1 - (m + 9)u)$. The excess is relative to
$n_{\min}/s$ and vanishes for distances well above $\sqrt{n_{\min}}$, but the
bound states the worst case.

**`mpfr`.** The exponent range of the numerical context
([`runtime-model.md`](runtime-model.md#numerical-context)) is
$2^{e_{\min} - 1} \le \lvert x \rvert < 2^{e_{\max}}$ with
$e_{\min} = -1073741823$ and $e_{\max} = 1073741823$
([`numerical_context.hpp`](../../modules/core/include/mahoqc/core/numerical_context.hpp)),
and $n_{\min}$ is $2^{e_{\min} - 1}$. The reader accepts every nonzero decimal
that does not round to zero, so the checks can trigger: the underflow check for
two atoms closer than about $2^{(e_{\min} - 1)/2} \approx 10^{-161614249}$
bohr, for example at $0$ and $10^{-200000000}$ bohr, and the overflow check for
coordinate differences of about $2^{e_{\max}/2} \approx 10^{161614248}$ bohr.
They cannot trigger for any physically meaningful geometry. `mpfr` has no
subnormal numbers: a component square below $n_{\min}$ is rounded to $0$ or to
$n_{\min}$, with an absolute error of up to $n_{\min}$. The bound of
[Precision](#precision) therefore holds for `mpfr` with the $(m + 9)$ form
when $s \ge n_{\min} / u$, that is, for distances of at least
$2^{(e_{\min} - 1 + p)/2}$ bohr; at $p = 1024$ that is about
$10^{-161614094}$ bohr. Below it, but above the check, the bound of
[Precision](#precision) is not claimed for `mpfr`.

<a id="the-executable-mahoqc-system"></a>
## The executable `mahoqc-system`

`mahoqc-system` follows [`runtime-model.md`](runtime-model.md#executables): it
is invoked as `mahoqc-system <input.json>` or `mahoqc-system -`, writes the
output document to standard output, and exits with status 0 on success and 1
otherwise. Its sources live in `apps/` under the layout that the first
executable establishes.

### Steps

1. Read the document and the run settings with `io::load_input_document` and
   `io::read_run_settings`.
2. Establish the numerical context and select the instantiation for
   `numerics.scalar_type`.
3. Read the input with `io::read_input<Real>`.
4. Build the molecule with `system::make_molecule`.
5. Compute $E_{\mathrm{nuc}}$ with `system::nuclear_repulsion_energy`.
6. Write the output document with `io::success_document`, or the error document
   with `io::error_document` when any step throws.

The executable links `linalg` only to fill the `blas_lapack` description and
the thread count of the provenance record in the same way as every other
executable ([`input-output-schema.md`](input-output-schema.md#provenance)); it
makes no linear-algebra call.

Details fixed when the executable was implemented:

- The sources are in [`apps/system/`](../../apps/system/main.cpp), the layout
  of [`apps/README.md`](../../apps/README.md); the CMake target is
  `mahoqc-system`.
- After step 1 the executable sets the thread count of the BLAS and LAPACK
  library to `numerics.threads` with `linalg::set_backend_threads`, as
  [`backend_control.hpp`](../../modules/linalg/include/mahoqc/linalg/backend_control.hpp)
  requires of an executable, so that the count in the provenance record is the
  one the input requested. This is a setting, not a linear-algebra operation.
  When `linalg::backend_threads` cannot report the count, the provenance
  writes `null` for it.
- The call is made for every scalar type, before the type is selected. A count
  that `set_backend_threads` rejects is reported as an error document of kind
  `invalid_input` located at `numerics.threads`, with the message of
  `linalg`. Under [`linear-algebra.md`](linear-algebra.md#back-end-threads-and-identity)
  these are a count above the range of `int` with the OpenBLAS thread control,
  and any count above 1 with a library declared serial (`MAHOQC_BLAS_SERIAL`),
  for which `linalg` throws `unsupported`. A build with a serial library
  therefore rejects `threads` above 1 for every scalar type, including
  `binary128` and `mpfr`, whose MPLAPACK back ends are serial anyway. A
  library with no thread control that is not declared serial rejects every
  count, including 1; that is a property of the build, and its `unsupported`
  error, without a location, is passed on unchanged.
- A wrong number of arguments is reported like every other failure, by an
  error document on standard output with kind `invalid_input`, no location,
  and the message
  `usage: mahoqc-system <input.json>, or mahoqc-system - to read the input from standard input`,
  and exit status 1, so that standard output carries JSON only and the exit
  status follows [`runtime-model.md`](runtime-model.md#executables).

<a id="input-document"></a>
### Input document

The input is the `mahoqc-input` document of
[`input-output-schema.md`](input-output-schema.md) ("Input document"), version 2,
with no new keys.

- `schema`, `system`, and `numerics` are required; `output` is optional and
  has no effect, because `mahoqc-system` writes no side-car file.
- `method` and `basis` are optional and are treated as
  [`input-output-schema.md`](input-output-schema.md) ("Input document")
  specifies: each, when present, must be an object, which `io` checks; it is
  accepted without further checks, not used by `mahoqc-system`, and echoed in
  the `input` of the output document as given. A user can therefore run the
  same complete input through `mahoqc-system` to obtain $E_{\mathrm{nuc}}$ and
  the electron counts. `method` and `basis` are keys the schema defines, not
  unknown keys, so the rule that an unknown key is an error does not apply to
  them.
- `numerics.thresholds`, when given, must be the empty object, as in M0;
  `system` defines no threshold.

Example:

```json
{
  "schema": { "name": "mahoqc-input", "version": 2 },
  "system": {
    "geometry": {
      "unit": "bohr",
      "atoms": [
        { "element": "H", "position": [0, 0, 0] },
        { "element": "H", "position": [0, 0, 1.4] }
      ]
    },
    "charge": 0,
    "multiplicity": 1
  },
  "numerics": { "scalar_type": "binary64" }
}
```

### Output document

The output is the `mahoqc-output` document of
[`input-output-schema.md`](input-output-schema.md) ("Output document"), version 3.
`provenance.program` is `mahoqc-system`, `thresholds` is `{}`, and `warnings`
is empty. `results` has these members, in this order:

| Member | Content | Unit |
| --- | --- | --- |
| `nuclear_repulsion_energy` | $E_{\mathrm{nuc}}$, a real quantity `{ "value": …, "unit": "hartree" }` ([`GEO-EQ-004`](../formulation/system/molecular-system.md#geo-eq-004)) | `hartree` |
| `electron_count` | $N$, an integer ([`GEO-EQ-005`](../formulation/system/molecular-system.md#geo-eq-005)) | none |
| `alpha_electron_count` | $N_{\alpha}$, an integer ([`GEO-EQ-009`](../formulation/system/molecular-system.md#geo-eq-009)) | none |
| `beta_electron_count` | $N_{\beta}$, an integer ([`GEO-EQ-010`](../formulation/system/molecular-system.md#geo-eq-010)) | none |

The energy is written in the form of [`scalar-types.md`](scalar-types.md#output)
for the scalar type of the run. Counts are plain JSON integers, as
[`input-output-schema.md`](input-output-schema.md) ("Quantities") specifies
for counts. For the input above:

```json
"results": {
  "nuclear_repulsion_energy": { "value": 7.142857142857143e-01, "unit": "hartree" },
  "electron_count": 2,
  "alpha_electron_count": 1,
  "beta_electron_count": 1
}
```

The charge, the multiplicity, and the geometry are not repeated in `results`;
they are in the `input` echo. No gradient is computed (owner decision 6).

## Tests

The module tests follow [`scalar-types.md`](scalar-types.md) ("Instantiation and
build"):
they are written once and run for every enabled real type, in the plain and the
hostile environment of [`../verification/README.md`](../verification/README.md#hostile-environment).
Their oracles and tolerances are specified in
[`system.md`](../verification/system.md).

## Decisions made in drafting

| Topic | Decision | Alternative not taken |
| --- | --- | --- |
| Templates | Over `Real` only | Over `Scalar`, including complex types |
| Position type | `std::array<Real, 3>` | `linalg::Vec3<Real>`, which would add a dependency on `linalg` |
| Element table | `constexpr` array in source, linear search | A data file under `data/`; a hash map |
| Coincidence test | Exact equality in the working type, after conversion to bohr | Comparison of decimal texts; a distance tolerance |
| Order of checks | Elements, then electron count and multiplicity, then coincidence | Geometry before electronic state |
| Underflow or overflow of a distance | `invalid_input` at atom $j$ of the pair, without scaling (judge's decision L-06, 2026-12-08) | `numerical_failure` without a location; scaled evaluation of the distance |
| Summation | Recursive, fixed pair order, no compensation | Pairwise or compensated summation |
| binary32 for large molecules | At most 58 nuclei, from $\gamma_{m+6} \le 10^{-4}$; more is `invalid_input` at `system.geometry` (owner decision, 2026-12-08) | The measured limit of about 1300 atoms; a different summation; binary32 results for testing only |
| `method` and `basis` in the input | Accepted, not checked beyond being objects, echoed (as [`input-output-schema.md`](input-output-schema.md) specifies; judge's decision M-01, 2026-12-08) | Rejected with `invalid_input` |
| Provenance of `mahoqc-system` | Links `linalg` to report the back end | Writes `"unknown"` for the back end |
