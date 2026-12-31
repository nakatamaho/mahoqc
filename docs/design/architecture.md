# Architecture

Status: Accepted by the owner on 2026-12-08 with milestones M0 and M1. Sections
marked "open" are decided by the milestone that needs them
([`ROADMAP.md`](../../ROADMAP.md)).

<a id="modules"></a>
## Modules

MahoQC is a set of modules. Each module is a library with its own headers,
sources, and tests. A module that performs a calculation has one executable in
[`apps/`](../../apps/README.md); `core`, `linalg`, and `io` have none. Invocation,
threads, and error reporting are specified in
[`runtime-model.md`](runtime-model.md).

| Layer | Module | Responsibility |
| --- | --- | --- |
| 0 | `core` | Scalar-type support, mathematical and physical constants, units, error reporting |
| 0 | `linalg` | Dense matrix and tensor containers, BLAS/LAPACK dispatch |
| 0 | `io` | JSON input and output, binary side-car files, schema versions |
| 1 | `system` | Elements, geometry, charge and multiplicity, nuclear repulsion, rigid-motion (translation and rotation) vectors (M5, owner decision of 2026-12-13) and their orthonormalization (M5, judge decision of 2026-12-13) |
| 1 | [`gausslet`](gausslet-integrals.md) | One-dimensional gausslets: line, coordinate map, mapped basis, its integrals and the Gaussian sum for the Coulomb kernel (G0, G1) |
| 1 | `basis` | Slater-type and Gaussian-type basis functions |
| 2 | `integrals` | One- and two-electron integrals |
| 2 | [`symmetry`](symmetry.md) | Molecular point groups, geometry projection, representations and adapted AOs |
| 2 | `scf` | Self-consistent-field driver and Hartree–Fock (RHF, UHF, ROHF) |
| 2 | [`optimization`](gradients.md#modules) | Method-independent Cartesian trust-region BFGS geometry optimization behind its own energy-and-gradient provider interface (M5, owner decision of 2026-12-13) |
| 2 | [`frequencies`](gradients.md#modules) | Method-independent finite-difference Hessian of gradients, mass weighting, projection and harmonic analysis behind its own gradient provider interface, which also returns the energy (M5, owner decision of 2026-12-13; energy required by judge decision of 2026-12-13) |
| 2 | [`rdm`](rdm.md) | Packed reduced density matrices of orders 1 to 4, contraction, expectation values and N-representability conditions, independent of the method that produces them (M8 part A, reviewed and judged on 2026-12-23) |
| 2 | [`gausslet_product`](gausslet-product.md) | Product basis of mapped gausslets, factored one-body operator and two-index interaction (G2, owner decision of 2026-12-26; part A, plan and one-body operator, and part B, interaction, implemented; part C, the error of the diagonal rule, is test code; part D, content of the export and rebuild, implemented) |
| 3 | [`scf_gradient`](gradients.md) | Hartree–Fock nuclear gradients and the Hartree–Fock adapters to the provider interfaces of `optimization` and `frequencies` (M5); the [contraction of correlation weights](mp2-gradients.md#contraction) with the derivative integrals (M10, part C); an [evaluator with a method](mp2-gradients.md#path-evaluator) for paths (part E) |
| 3 | [`gausslet_scf`](gausslet-rhf.md) | Closed-shell Hartree–Fock in the product basis of gausslets by factored actions (G3, owner decision of 2026-12-28; part A, Fock action and energy of a determinant, and part B, the solver, implemented) |
| 3 | `nddo` | NDDO semi-empirical Hamiltonians |
| 3 | `dispersion` | Dispersion and related empirical corrections |
| 3 | `xtb` | Extended tight-binding Hamiltonians |
| 3 | `dft` | Grids and exchange-correlation functionals |
| 4 | `posthf` | Correlated wave-function methods; the [common reference and the unrelaxed densities](mp2-gradients.md#spin-reference) of the second-order energy (M10, part A) and its [two-electron weight](mp2-gradients.md#contraction-schedule) for one pair of shells (part C); the [density matrices](mp2-gradients.md#density-matrices) of the second-order energy (part D), for which it depends on `rdm` |
| 4 | [`ci`](ci.md) | Determinant configuration interaction: strings, determinant spaces, spin, Hamiltonian action and roots (M7, owner decision on the review of 2026-12-19) |
| 4 | [`cc`](cc.md) | CCSD and CCSD(T) for RHF, UHF and ROHF references behind a contraction interface (M9; parts A to E, the module, part F, `mahoqc-cc`, and part G, regressions, samples and comparisons, implemented, reviewed and judged; closed on 2026-12-26) |
| 4 | [`response_gradient`](mp2-gradients.md#response) | Orbital response, relaxed and energy-weighted density of a correlation energy, independent of the method, for RHF, UHF and ROHF (M10, parts B and B2, implemented); the weights that [`scf_gradient`](mp2-gradients.md#contraction) contracts |
| 4 | [`gausslet_mp2`](gausslet-mp2.md) | Closed-shell second-order energy in the product basis of gausslets (G5, owner decision of 2026-12-30; part A, virtual space, energy in it and cuts to natural orbitals, part B, step in the whole basis and arrays of the active space, and part C, the program, implemented) |
| 4 | [`gausslet_cc`](gausslet-cc.md) | Closed-shell coupled cluster in the product basis of gausslets (G6, owner decision of 2026-12-30; part A, CCSD of an active space by `cc`, its residual in the whole basis, the ratio to the second-order step and the singles outside, and part B, the program, implemented) |
| 4 | `periodic` | Periodic boundary conditions |
| 4 | `relativistic` | Relativistic Hamiltonians |

A module is created when its milestone starts, not before.

`mahoqc-gausslet-scf` is the executable of `gausslet_scf`. It also exports the
result of `gausslet_product`, which has none of its own; writer and reader of
that format are in `apps/common` ([`gausslet-executable.md`](gausslet-executable.md#files)).
`mahoqc-gausslet-mp2` is the executable of `gausslet_mp2`. It takes the output
document and the export of the first program as its input ([`gausslet-mp2.md`](gausslet-mp2.md#reference)).
`mahoqc-gausslet-cc` is the executable of `gausslet_cc`. It takes the output
document of the second program with its active space, and through it that of the
first one ([`gausslet-cc.md`](gausslet-cc.md#program)).

The executable `mahoqc-optimize` drives `optimization` and
`mahoqc-frequencies` drives `frequencies`, each with an adapter of a method
module to that module's provider interface (in M5 the Hartree–Fock adapters
of `scf_gradient`); `scf_gradient` also has its own
executable, `mahoqc-scf-gradient` ([`gradients.md`](gradients.md#modules)).

## Dependency rule

A module may depend only on modules in a lower layer, or on a module in its own
layer that is listed as a dependency in its design document. Cycles are
forbidden. The modules of layer 0 have no dependencies within the layer
other than these: `linalg` and `io` depend on `core`. `io` does not depend on
`linalg`; what the output records about the BLAS and LAPACK library is supplied
by the executable. In layer 1, `basis` depends on `system`
([`basis.md`](basis.md), "Responsibility and dependencies"), besides `core` and
`io`; `integrals` depends on `core`, `linalg`, `system`, and `basis`
([`integrals.md`](integrals.md), "Responsibility and dependencies"). The
[`scf` module](scf.md#responsibilities-and-interface) depends only on `core`
and `linalg`; the executable obtains the integrals and spin counts via the
public module interfaces. `system` depends on `core` and `io` and not on
`linalg` ([`system.md`](system.md)); its M5 additions (nuclear repulsion
gradient, rigid-motion vectors and their orthonormalization by modified
Gram–Schmidt) use plain arrays and keep this so (judge decision of
2026-12-13, [`gradients.md`](gradients.md#rigid-motion-vectors)). In layer 2, `optimization` and `frequencies` each depend only on
`core`, `linalg`, and `system`, and not on each other (owner decision of
2026-12-13); in layer 3, `scf_gradient` depends on `core`, `linalg`,
`system`, `basis`, `integrals`, `symmetry`, `scf`, `optimization`, and
`frequencies`, for whose provider interfaces it supplies adapters ([`gradients.md`](gradients.md#modules)); in layer 4, `ci` depends on `core`, `linalg`, `scf`, `symmetry` and `posthf` ([`ci.md`](ci.md)), of which M7 part A links only `core` and `linalg`. In M8 `rdm` in layer 2 depends only on `core` and `linalg` (part A), and `ci` depends on `rdm` (part B), never the reverse ([`rdm.md`](rdm.md#modules-and-dependencies)). In M9 `cc` in layer 4 may depend on `core`, `linalg`, `scf`, `symmetry` and `posthf`, of which part A links only `core` and `linalg` and part B also `scf` and `posthf`, and not on `ci` ([`cc.md`](cc.md#modules)); since M11 part E it also depends on `rdm`, for the container of its [density matrices](cc-gradients.md#order-two). `gausslet` in layer 1 depends on `core` and `linalg`; `gausslet_product` in layer 2 on `core`, `linalg`, `system` and `gausslet` ([`gausslet-product.md`](gausslet-product.md#module-and-layering)); `gausslet_scf` in layer 3 on `core`, `linalg`, `system`, `gausslet`, `gausslet_product` and `scf` ([`gausslet-rhf.md`](gausslet-rhf.md#module)); `gausslet_mp2` in layer 4 on `core`, `linalg`, `system`, `basis`, `gausslet`, `gausslet_product` and `gausslet_scf`, not on `integrals`, `posthf` or `cc` ([`gausslet-mp2.md`](gausslet-mp2.md#module)); `gausslet_cc` in layer 4 on `core`, `linalg`, `cc`, `gausslet`, `gausslet_product`, `gausslet_scf` and `gausslet_mp2` ([`gausslet-cc.md`](gausslet-cc.md#module)). In M10 `response_gradient` in layer 4 depends on `core`, `linalg`, `scf` and `symmetry` alone and on no module of a correlation method ([`mp2-gradients.md`](mp2-gradients.md#response-interfaces)); a test reads its includes and links. The rule is enforced by the CMake target graph: a module links only
the targets it is allowed to use, and its public headers include only those
modules' public headers.

## Module layout

```text
modules/<name>/
  CMakeLists.txt
  include/mahoqc/<name>/    public headers
  src/                      implementation
  data/                     published parameter sets with provenance records
  tests/                    unit and scientific tests
```

Topic documents use subdirectories in `docs/notes/`, `docs/derivations/`,
and `docs/formulation/`. Module design and verification documents use the
flat M2 layout, for example [`design/scf.md`](scf.md) and
[`verification/scf.md`](../verification/scf.md).

## Scalar types

Quantum-chemistry code is written as templates over a scalar type. Real and
complex scalars are both supported; a formulation states when it is restricted
to the real case.

- No `double` or `float` appears in quantum-chemistry code except as a template
  argument at an instantiation site.
- No bare floating-point literal and no `M_PI` appears in templated code.
  Constants are obtained from `core` at the working precision.
- Thresholds are derived from the precision of the scalar type by a documented
  rule and are reported in the output.

These points are specified in [`scalar-types.md`](scalar-types.md).

## Linear algebra

Matrices are stored column-major and indexed from zero. For binary32 and
binary64 the `linalg` module calls BLAS and LAPACK directly. For other scalar
types it dispatches to MPLAPACK, a multiple-precision implementation of the same
routines, which is a general-purpose numerical dependency.

Every size and index is a `std::int64_t`. MahoQC defines its own containers
and views; they are specified in [`linear-algebra.md`](linear-algebra.md).

<a id="external-numerical-dependencies"></a>
## External numerical dependencies

| Library | Purpose | Version |
| --- | --- | --- |
| BLAS and LAPACK, ILP64 | Linear algebra for binary32 and binary64 | Any conforming implementation; the one in use is recorded in the output |
| MPLAPACK | Linear algebra for the other scalar types | `master` at commit `f1575f6` of <https://github.com/nakatamaho/mplapack> |
| gmpfrxx_mkII | C++ interface to MPFR for the `mpfr` scalar type | 1.5.0 of <https://github.com/nakatamaho/gmpfrxx_mkII> |
| GMP, MPFR, MPC | Arithmetic underneath gmpfrxx_mkII and MPLAPACK | Provided by the system; the versions in use are recorded in the output |
| C library | Elementary functions of the IEEE types | Provided by the system; the version in use is recorded in the output |

MahoQC has no other dependency. The JSON reader and writer and the SHA-256
checksum are implemented in the `io` module, the latter from its published
specification, which is added to the bibliography when it is implemented. A
general JSON library is not used, because the reader must keep the decimal text
of every number.

These are general-purpose numerical libraries. The versions are pinned; a change
of version is a recorded decision.

MahoQC and MPLAPACK use the same gmpfrxx_mkII, version 1.5.0. MPLAPACK at
`f1575f6` bundles version 1.4.3, so it is built with one change: the official
`gmpfrxx_mkII.1.5.0.tar.xz` release archive is placed in its
`external/gmpfrxx_mkII/download/` directory and the bundled version in its
`CMakeLists.txt` is set to `1.5.0`. MPLAPACK is configured with the binary128
and MPFR back ends only, with `MPLAPACK_INTEGER_BITS` set to 64, and with
position-independent code, so that its static libraries link into the MahoQC
executables. The script
[`tools/ci/build-mplapack.sh`](../../tools/ci/build-mplapack.sh) carries out
this recipe: it downloads both archives, checks them against SHA-256 values
recorded in the script, applies and checks the version change, and builds and
installs into a given prefix. It then writes a build manifest into the prefix
that records the commit, the archive hashes, and the compilers; its `--check`
mode repeats the checks of an installation and compares its manifest. CI uses
the same script, caches its result, and checks every restored installation.

The source revision of the MPLAPACK build in use is recorded in the provenance
of every output document together with the package version
([`input-output-schema.md`](input-output-schema.md#provenance)). CMake cannot
determine it from the installed package, so the build states it in the cache
variable `MAHOQC_MPLAPACK_REVISION`, a string with default `unknown`. The build
recipe for the pinned version passes `-DMAHOQC_MPLAPACK_REVISION=f1575f6`; CI
and the README read this value from the field `mplapack_commit_short` of the
build manifest.

## Units and constants

All internal quantities are in Hartree atomic units
([`NOT-EQ-001`](../formulation/notation.md#not-eq-001)). Conversion happens only
at the input and output boundary. Conversion factors come from one stated CODATA
release and are defined in exactly one place in `core`.

The release is CODATA 2022. The constants, the conversion factors, and the
handling of methods that were parametrized with older factors are specified in
[`units-and-constants.md`](units-and-constants.md).

## Executables and data

Each executable reads a JSON document and writes a JSON document to standard
output. The JSON input gives a geometry either inline or as a reference to an XYZ
file; coordinates without a stated unit are in angstrom. Diagnostics go to standard error. Large arrays are written to binary
side-car files that the JSON output describes: element type, shape, byte order,
index order, symmetry packing, and checksum. Every input and output carries a
schema version, and every output carries a provenance block.

The input and output schema is defined by MahoQC and documented in this
repository. It is the authoritative format. Interchange with other software is
provided by converters that sit outside the modules:

- QCSchema, for a stated version of that specification;
- the integral file format defined by
  [Knowles and Handy (1989)](../references/bibliography.md#knowles-1989),
  commonly called FCIDUMP, for molecular-orbital integrals.

The native schema is designed so that the quantities QCSchema defines can be
mapped to it without loss. Converters are written from the specifications,
under the limits of
[`SOURCE_INDEPENDENCE.md`](../../SOURCE_INDEPENDENCE.md#interface-specifications-maintained-as-source),
not from the readers or writers of another program.

The schema is specified in [`input-output-schema.md`](input-output-schema.md)
and the side-car files in [`side-car-format.md`](side-car-format.md).

<a id="build-and-install-layout"></a>
**Build and install layout (M2 part C;
[`basis.md`](basis.md#data-directory)).** The build tree has the layout of an
installed tree. The executables `mahoqc-<module>` are built into
`<build>/<bindir>/` and installed into `<prefix>/<bindir>/`; the basis-set data
directory `modules/basis/data/bse/` is copied into
`<build>/<datadir>/mahoqc/basis/bse/` and installed into
`<prefix>/<datadir>/mahoqc/basis/bse/`. `<bindir>` and `<datadir>` are
`CMAKE_INSTALL_BINDIR` and `CMAKE_INSTALL_DATADIR` of `GNUInstallDirs`, by
default `bin` and `share`.

- The build-tree copy mirrors the source directory: when a file is added,
  removed, or changed there, the build removes the copy and copies the
  directory again ([`MahoqcDataMirror.cmake`](../../cmake/MahoqcDataMirror.cmake)).
  The install rule removes an earlier installed data directory before it
  copies the directory, so no file of an earlier installation stays behind.
- The relative data path from `<bindir>` to the data directory is computed at
  configure time and passed to each executable as a compile definition.
  Configuration fails when `CMAKE_INSTALL_BINDIR` or `CMAKE_INSTALL_DATADIR`
  is absolute or has a component `..`, and when `BUILD_SHARED_LIBS` is true:
  the MahoQC libraries are static, so that an installed tree can be moved as
  a whole ([`MahoqcInstallDirs.cmake`](../../cmake/MahoqcInstallDirs.cmake)).
  Libraries outside MahoQC (BLAS and LAPACK, MPLAPACK) keep in the installed
  executable the path they were linked from.
- Only the executables and the data directory are installed; the libraries,
  headers, and tests are not.
