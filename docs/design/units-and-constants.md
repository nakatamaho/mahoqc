# Units and constants

Status: Accepted by the owner on 2026-12-08 with milestones M0 and M1. The `core`
module implements it, and it is normative.

This document specifies the units MahoQC computes in, the physical constants it
uses, and how conversion factors are obtained. Number handling follows
[`scalar-types.md`](scalar-types.md).

## Internal units

All quantities inside MahoQC are in Hartree atomic units
([`NOT-EQ-001`](../formulation/notation.md#not-eq-001)): energy in hartree,
length in bohr, mass in electron masses, charge in elementary charges. A module
other than `core` and `io` converts units only when it loads a published
parameter set that is tabulated in other units, and it does so through the
conversion interface of `core`.

## Constants set

MahoQC uses the CODATA 2022 recommended values
([`codata-2022`](../references/bibliography.md#codata-2022)). The set is named
`CODATA2022`, and that name is written to every output.

The values below were transcribed from the tables of recommended values and of
atomic units in that reference, and were checked a second time against the
printed pages. Digits in parentheses are the standard uncertainty in the last
digits as published; MahoQC does not use them in computation.

### Exact constants

These values are exact by the definition of the SI.

| Constant | Identifier | Value | Unit |
| --- | --- | --- | --- |
| Speed of light in vacuum | `speed_of_light` | `299792458` | m s⁻¹ |
| Planck constant | `planck_constant` | `6.62607015e-34` | J Hz⁻¹ |
| Elementary charge | `elementary_charge` | `1.602176634e-19` | C |
| Boltzmann constant | `boltzmann_constant` | `1.380649e-23` | J K⁻¹ |
| Avogadro constant | `avogadro_constant` | `6.02214076e23` | mol⁻¹ |

<a id="adjusted-constants"></a>
### Adjusted constants

| Constant | Identifier | Value as published | Unit |
| --- | --- | --- | --- |
| Bohr radius | `bohr_radius` | `5.29177210544(82)e-11` | m |
| Hartree energy | `hartree_energy` | `4.3597447222060(48)e-18` | J |
| Electron mass | `electron_mass_in_u` | `5.485799090441(97)e-4` | u |
| Inverse fine-structure constant | `inverse_fine_structure_constant` | `137.035999177(21)` | 1 |

### Exact unit definitions

| Unit | Definition |
| --- | --- |
| angstrom | `1e-10` m |
| electron volt | `elementary_charge` joule per coulomb |
| thermochemical calorie | `4.184` J, from [`nist-sp811-2008`](../references/bibliography.md#nist-sp811-2008) |

"Calorie" in MahoQC always means the thermochemical calorie. Other calories,
such as the International Table calorie, are not used.

## Rules

1. **One definition site.** The values above appear in exactly one place in the
   `core` module. No other file contains a physical constant or a conversion
   factor of the `CODATA2022` set. The tabulated values that tests compare
   against are kept at the same site and are marked as test data. A
   method-specific set, described below, is defined once, in the module of its
   method, through the same `core` interface.
2. **Decimal text, exact meaning.** Each value is stored as the decimal text
   above without the uncertainty digits, and denotes exactly that decimal
   number. It is converted to the working scalar type by correctly rounded
   conversion.
3. **Derived factors are computed.** A conversion factor is computed from the
   values above at the working precision, by the expression in the table of
   derived factors and by no other. A derived factor is never stored as a
   second literal. The adjusted constants are rounded independently, so a
   physical identity among them holds only to about their published precision:
   the Hartree energy computed from the Bohr radius and the fine-structure
   constant differs from the listed value by about one part in `10^12`. Using
   one fixed expression per factor keeps every result a single function of the
   set.
4. **A constants set is immutable.** A new CODATA release is added as a new named
   set. An existing set is never edited.
5. **`CODATA2022` is the default set, and the only general set for production
   results; the sole exception is a method-specific set, described below.** An
   earlier CODATA release MAY be added as a named set for two purposes only:
   verification, and compatibility with a program or publication that used that
   release. It is added when such a need arises, from a verified reference, and
   a result computed with it names the set in its output.
6. **Uncertainties are not propagated.** The published uncertainty of a constant
   is far larger than binary64 rounding. MahoQC treats the published value as
   exact by convention, so that a result is a reproducible function of its
   input and of the named constants set.

<a id="derived-conversion-factors"></a>
## Derived conversion factors

| Conversion | Expression | Value, first digits |
| --- | --- | --- |
| bohr to angstrom | `bohr_radius / 1e-10` | 0.529177210544 |
| hartree to electron volt | `hartree_energy / elementary_charge` | 27.211386245981 |
| hartree to kJ mol⁻¹ | `hartree_energy * avogadro_constant / 1000` | 2625.4996394792 |
| hartree to kcal mol⁻¹ | `hartree_energy * avogadro_constant / (1000 * 4.184)` | 627.50947406290 |
| hartree to cm⁻¹ | `hartree_energy / (planck_constant * speed_of_light * 100)` | 219474.63136314 |
| hartree to kelvin | `hartree_energy / boltzmann_constant` | 315775.02480399 |
| unified atomic mass unit to electron mass | `1 / electron_mass_in_u` | 1822.8884862781 |
| speed of light in atomic units | `inverse_fine_structure_constant` | 137.035999177 |

The values in the last column are for orientation and for tests; the code
computes them. The reference also tabulates the hartree in electron volts and in
kelvin. The computed factors agree with those tabulated values within the
published uncertainties, and a test checks this.

## Input and output

- Every numerical quantity in an output document states its unit.
- A geometry given without a length unit is read as angstrom. Any other input
  quantity without a unit is an error.
- Input accepts the units listed in the input and output schema and converts
  them to atomic units when the input is read.
- Output is in atomic units. Values in other units are additional fields, never
  replacements.
- The output records the name of the constants set.

<a id="unit-names"></a>
### Unit names

A unit is written in a document by its name in lower case, in the singular.

| Name | Unit | Use |
| --- | --- | --- |
| `hartree` | Hartree energy | Energies; atomic unit |
| `bohr` | Bohr radius | Lengths; atomic unit |
| `angstrom` | `1e-10` m | Input lengths only (geometries; the trust radii of `mahoqc-optimize`) |
| `second` | SI second | Timings in the `run` record of the output only |
| `dimensionless` | None | Quantities without a unit that are written as quantities, such as the overlap matrix of `mahoqc-integrals` (owner decision 4 of 2026-12-09) |
| `hartree_per_bohr` | Hartree energy per bohr radius | Nuclear gradients and forces of `mahoqc-scf-gradient` (M5 part B) and `mahoqc-optimize` (M5 part C); atomic unit |
| `hartree_per_bohr_squared` | Hartree energy per bohr radius squared | Initial Hessian scale and Cartesian Hessian diagnostics |
| `hartree_per_bohr_squared_per_electron_mass` | Mass-weighted curvature | External residuals |
| `electron_mass` | Electron mass | Resolved masses |
| `unified_atomic_mass_unit` | Unified atomic mass unit | Tabulated masses and overrides |
| `reciprocal_centimeter` | Inverse centimeter | Wavenumbers |
| `electronvolt` | Electron volt | Additional energies of `mahoqc-nddo`, parameter data (M14, proposed) |
| `kilocalorie_per_mole` | Thermochemical kilocalorie per mole | Additional value of the heat of formation (M14, proposed) |
| `reciprocal_bohr`, `reciprocal_angstrom`, `reciprocal_angstrom_squared` | Inverse lengths | Parameter data only (M14, proposed) |

`second` is not an atomic unit. It is used only for the wall time and other
timings of the `run` record, which are not results and are never converted to
atomic units. Names for further units are added to this table when a module
first writes them.

## Methods parametrized with other constants

Some methods, in particular semi-empirical ones, were parametrized with the
conversion factors of their time. Reproducing their published results requires
those factors. Such a method defines its own named constants set, with values
taken from the publication that defines the method and recorded under the rules
for published parameter sets in
[`SOURCE_INDEPENDENCE.md`](../../SOURCE_INDEPENDENCE.md#published-parameter-sets).
The set is used only inside that method and its name is written to the output.

The first is `MNDO1977` for MNDO, AM1 and PM3 (M14, part B) and later PM6: bohr 0.529167 Å and hartree 27.21 eV ([`PM6-EQ-001`](../formulation/nddo/pm6.md#pm6-eq-001), [use](nddo.md#constants)). Its one definition site is [`constants.hpp`](../../modules/nddo/include/mahoqc/nddo/constants.hpp) of the `nddo` module.

## Isotope data

- **Atomic masses.** Isotopic masses and standard atomic weights are not part of
  CODATA. No energy calculation on the roadmap up to PM6 needs them; a molecule
  is defined by its nuclear charges. Their source is chosen when a milestone
  first needs masses. For M5 (harmonic frequencies) the owner decided on
  2026-12-13 to use neutral-atom masses of the most abundant isotope from
  AME2020, with the choice of isotope based on Meija et al. (2016); the data
  format and import procedure are in [`gradients.md`](gradients.md#isotope-mass-data).
  Part D installs the data separately from CODATA.
