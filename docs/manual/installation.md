# Installation

Verified at M11

This page tells you how to build the MahoQC executables, which scalar types a
build provides, and how to run the tests. The authoritative statements are in
[`docs/design/architecture.md`](../design/architecture.md) (dependencies,
build and install layout), [`docs/design/scalar-types.md`](../design/scalar-types.md)
(scalar types) and [`docs/verification/README.md`](../verification/README.md)
(test run time, hostile environment).

<a id="requirements"></a>
## Requirements

| Requirement | Needed for | Notes |
| --- | --- | --- |
| C++20 compiler: GCC or Clang | Everything | Clang cannot build `binary128`; the full configuration uses GCC. Clang is no longer tested since 2026-12-29 (owner decision) |
| CMake 3.25 or later, a build tool (Ninja for the presets) | Everything | `CMakePresets.json` uses the Ninja generator |
| BLAS and LAPACK with 64-bit integers (ILP64) | Everything | For example OpenBLAS built for ILP64, `libopenblas64-pthread-dev` on Debian and Ubuntu. A configure-time probe fails when the library reads 32-bit integers. A library other than OpenBLAS has no thread control and must be declared serial with `-DMAHOQC_BLAS_SERIAL=ON` |
| MPLAPACK at commit `f1575f6`, with GMP, MPFR and MPC | `binary128` and `mpfr` | Built by [`tools/ci/build-mplapack.sh`](../../tools/ci/build-mplapack.sh) (about half an hour on six cores); see the [README](../../README.md) |
| Bash, standard shell utilities including `sed` and `sha256sum`, `jq`, Python 3 with NumPy | Running the examples as printed; two tests of G5 and two of G6 | NumPy reads binary arrays in [Getting started](getting-started.md) and [Outputs](outputs.md#side-car-files). Without it one of the tests of G5 is skipped and one compares with a recorded value, and `gausslet-cc-two-electrons` and `gausslet-cc-whole-basis` of G6 are skipped; the last one is not registered with sanitizers |
| Python 3 with SymPy and mpmath | Tests, not executables | Without Python, repository checks and regressions are not registered. Missing packages cause failures (including M4), not just skips. |

Full QA needs a Git checkout and its index for the repository-policy test.
A source archive can build and install but cannot pass that test. Select
an interpreter with the packages above in **each** configure command
(substitute its absolute path for `/usr/bin/python3`). For hostile-locale
tests install `de_DE.UTF-8` or, with glibc locale sources, generate it with
`localedef -i de_DE -f UTF-8 "$PWD/de_DE.UTF-8"` in an empty directory
outside the checkout and export `LOCPATH="$PWD"` there before returning
to the checkout. Otherwise tests can skip.

At run time the executables need their linked shared libraries. A named
basis requires [basis-set data](#basis-set-data); inline shells do not.
`mahoqc-frequencies` also needs [isotope data](#isotope-data) unless you
supply an explicit mass for every atom in `frequencies.masses`.

<a id="configure-and-build"></a>
## Configure and build

The developer preset builds a Debug configuration with `binary32` and
`binary64` in `build/dev`:

```bash
cmake --preset dev -DPython3_EXECUTABLE=/usr/bin/python3
cmake --build --preset dev
ctest --test-dir build/dev --output-on-failure
```

A Release build with all four scalar types needs GCC and the MPLAPACK
installation prefix. `<prefix>` below is where `build-mplapack.sh` installed
MPLAPACK, and the revision is read from its build manifest:

```bash
revision="$(sed -n 's/^mplapack_commit_short=//p' <prefix>/share/mplapack/mahoqc-build-manifest)"
CC=gcc CXX=g++ cmake -S . -B build/release -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DMAHOQC_ENABLE_BINARY128=ON -DMAHOQC_ENABLE_MPFR=ON \
  -DMAHOQC_MPLAPACK_REVISION="$revision" \
  -DCMAKE_PREFIX_PATH=<prefix> -DPython3_EXECUTABLE=/usr/bin/python3
cmake --build build/release -j4
```

`MAHOQC_MPLAPACK_REVISION` only labels the outputs: it is written into
`provenance.libraries.mplapack` in builds with either extended type
([Outputs](outputs.md#provenance)). Without it the label is `unknown`.

<a id="cmake-options"></a>
### CMake options

| Option | Default | Effect |
| --- | --- | --- |
| `MAHOQC_ENABLE_BINARY128` | `OFF` | Build the `binary128` scalar type. Requires GCC and MPLAPACK; configuration fails with another compiler |
| `MAHOQC_ENABLE_MPFR` | `OFF` | Build the `mpfr` scalar type. Requires MPLAPACK (`find_package(mplapack)`) |
| `MAHOQC_MPLAPACK_REVISION` | `unknown` | The revision label when MPLAPACK is built in |
| `MAHOQC_BLAS_SERIAL` | `OFF` | Declare a BLAS without thread control serial; `numerics.threads` above 1 is then refused |
| `MAHOQC_ENABLE_LONG_TESTS` | `OFF` | Register the long checks, CTest label `long` |
| `MAHOQC_ENABLE_SANITIZERS` | `OFF` | AddressSanitizer and UndefinedBehaviorSanitizer (used by the `dev-sanitizers` preset) |
| `CMAKE_CXX_FLAGS_RELEASE` | `-O2 -DNDEBUG` | Flags of a Release build. Existing build directories retain their cached flags, possibly `-O3` |
| `MAHOQC_DEBUG_OPTIMIZATION` | `-O1` | Optimization of a build of type Debug, both presets included, or of no type. Set `-O0` to use a debugger |
| `CMAKE_INSTALL_BINDIR`, `CMAKE_INSTALL_DATADIR` | `bin`, `share` | Must be relative and without `..`; `BUILD_SHARED_LIBS` must stay off. See [isotope lookup](#isotope-data) before nesting directories |

<a id="scalar-types-of-a-build"></a>
### Scalar types of a build

| Scalar type | Built | Linear algebra |
| --- | --- | --- |
| `binary32` | Always | BLAS and LAPACK |
| `binary64` | Always | BLAS and LAPACK |
| `binary128` | With `MAHOQC_ENABLE_BINARY128=ON` (GCC only) | MPLAPACK |
| `mpfr` | With `MAHOQC_ENABLE_MPFR=ON` | MPLAPACK |

An input that requests a type the build does not contain is refused with an
error document of kind `unsupported` at `numerics.scalar_type`, message
`The scalar type <type> was not built into this program`. What each type gives
and costs is on the [Precision](precision.md) page.

<a id="layout-of-the-build-and-of-an-installation"></a>
## Layout of the build and of an installation

The build and installation use the same configured layout: executables in
`<bindir>`, data in `<datadir>/mahoqc/basis/bse` and `<datadir>/mahoqc/isotopes`.
With the default `CMAKE_INSTALL_BINDIR` (`bin`) and `CMAKE_INSTALL_DATADIR` (`share`), the
build contains:

| Path | Content |
| --- | --- |
| `<build>/bin/mahoqc-system`, `mahoqc-integrals`, `mahoqc-scf`, `mahoqc-symmetry`, `mahoqc-scf-gradient`, `mahoqc-optimize`, `mahoqc-frequencies`, `mahoqc-mp2`, `mahoqc-mp2-gradient`, `mahoqc-ci`, `mahoqc-cc`, `mahoqc-cc-gradient`, `mahoqc-fcidump`, `mahoqc-gausslet-scf`, `mahoqc-gausslet-mp2`, `mahoqc-gausslet-cc` | The executables; each prints its version with [`--version`](input-document.md#version) |
| `<build>/share/mahoqc/isotopes/` | Neutral-atom isotope data, provenance and AME2020 CC BY 3.0 notice |
| `<build>/share/mahoqc/basis/bse/` | The basis-set data directory, a mirror of `modules/basis/data/bse/` |

With these defaults, `cmake --install <build> --prefix <prefix>` installs the executables into
`<prefix>/bin/` and data into `<prefix>/share/mahoqc/basis/bse/` and
`<prefix>/share/mahoqc/isotopes/`;
libraries, headers and tests are not installed. An earlier installed data
directory is removed first.

<a id="basis-set-data"></a>
### Basis-set data

An executable that reads a named basis set (`basis.name`) finds the data
directory by exactly one rule
([`basis.md`](../design/basis.md#finding-the-data-directory)):

1. if the environment variable `MAHOQC_BASIS_DATA_DIR` is set, its value, which
   must be a nonempty absolute path;
2. otherwise the path compiled into the executable, relative to the directory
   of the running executable (read from `/proc/self/exe`). CMake computes it
   from `CMAKE_INSTALL_BINDIR` to `CMAKE_INSTALL_DATADIR/mahoqc/basis/bse`;
   the default is `../share/mahoqc/basis/bse`.

There is no fallback. A run with inline shells never looks for the directory.
The directory used is recorded in `run.data_directory` of the output, and the
files read in `provenance.data_files` ([Outputs](outputs.md#provenance)). The
basis sets of the data directory at this revision are listed under
[`mahoqc-integrals`](mahoqc-integrals.md#basis-sets).

[`mahoqc-gausslet-scf`](mahoqc-gausslet-scf.md), [`mahoqc-gausslet-mp2`](mahoqc-gausslet-mp2.md) and [`mahoqc-gausslet-cc`](mahoqc-gausslet-cc.md) read no data directory: their line data are part of the program.

<a id="isotope-data"></a>
### Isotope data

[`mahoqc-frequencies`](mahoqc-frequencies.md) looks for `most-abundant-isotopes.json`
independently of `MAHOQC_BASIS_DATA_DIR`. Set `MAHOQC_ISOTOPE_DATA_DIR` to
an absolute directory to override lookup, without fallback.

Automatic basis lookup uses the configured relative basis path intact.
Automatic isotope lookup takes its two lexical parents **before** joining the result
to the running executable's directory and appending `isotopes`. When the
path ends in `basis/bse` (including the default), this reaches the installed
sibling of `basis`. CMake also accepts `<datadir>/mahoqc/basis` or its `bin`
child as `<bindir>`. The relative paths are then `bse` and `../bse`,
respectively; both lead to `<exe-dir>/isotopes` instead. Prefer a separate
executable directory outside the basis subtree and both replaced data mirrors.

The table covers 84 elements (atomic numbers 1–83
except 43 and 61, plus 90–92). A missing element, digest mismatch or empty
or relative override gives `invalid_input` at `frequencies.masses`; failure
to locate or read the file gives `io_failure` there. An empty or relative
**basis** override instead gives `io_failure` at `basis.name` for named
bases. No isotope lookup is made if every atom has an explicit mass. The installed
`NOTICE.txt` credits AME2020, Wang et al. (2021), DOI 10.1088/1674-1137/abddaf,
CC BY 3.0. MahoQC selected and reformatted the masses.

<a id="tests"></a>
## Tests

```bash
ctest --test-dir build/release --output-on-failure
ctest --test-dir build/release -L M3          # one milestone
ctest --test-dir build/release -L regression  # the regression suite
```

| Label | Selects |
| --- | --- |
| `M0` … `M11` | The tests of one milestone (module tests, symbolic verification, regression cases, samples) |
| `G6` | The module and the program of [`mahoqc-gausslet-cc`](mahoqc-gausslet-cc.md) with samples and regression cases |
| `G5` | The module and the program of [`mahoqc-gausslet-mp2`](mahoqc-gausslet-mp2.md) with samples and regression cases |
| `G4`, `gausslet` | `G4`: the tests of [`mahoqc-gausslet-scf`](mahoqc-gausslet-scf.md) and its export with samples and regression cases; `gausslet`: the tests of G4 to G6 without these two. The modules of G0 to G3 have no label; `-R gausslet` selects everything of the line by its names, with symbolic checks, samples and regression cases |
| `core`, `linalg`, `io`, `system`, `basis`, `integrals`, `scf`, `symmetry`, `scf_gradient`, `response_gradient`, `optimization`, `frequencies`, `posthf`, `ci`, `rdm`, `cc` | The tests of one module (`optimization` also labels the tests of `mahoqc-optimize`) |
| `apps` | The test of `--version` for every executable, a test of the SCF symmetry handover that the programs with an SCF share, the tests of the MP2 gradients in `mahoqc-mp2-gradient`, `mahoqc-optimize` and `mahoqc-frequencies`, and those of the coupled-cluster gradients in `mahoqc-cc-gradient`, `mahoqc-optimize` and `mahoqc-frequencies` |
| `symbolic` | The symbolic verification of the derivations ([`tools/symbolic/`](../../tools/symbolic/verify_system.py)) |
| `regression` | The regression cases (`regression:<case>:<scalar tag>`) and the check of their files |
| `fast`, `slow` | The speed class of a regression case: `slow` runs longer than 10 s of CPU time in a Release build |
| `expected-error` | Regression cases whose specification is an error document |
| `samples` | The validation of every sample input (`sample:<sample>`) and the check of the samples directory |
| `oracle` | Ordinary M4 symmetry, M7 CI, M8 density matrix, M9 coupled-cluster, M10 MP2 gradient and M11 coupled-cluster gradient oracle tests as well as long integral oracle self-checks |
| `long` | Checks that take minutes to hours and, with MPFR, MP2 and coupled-cluster gradients and Hessians against differences of energies, and 46 selected tests of the MP2 gradients at 256 bits; registered only with `-DMAHOQC_ENABLE_LONG_TESTS=ON` |

A regression case is registered once per scalar type that the build enables
and the case lists; the scalar tags are `binary32`, `binary64`, `binary128`
and `mpfr-256`. The long checks of the default types are run with the commands below; those of
the other types need the options of the [build with four types](#scalar-types-of-a-build) as well.

```bash
cmake -S . -B build/long -DMAHOQC_ENABLE_LONG_TESTS=ON -DPython3_EXECUTABLE=/usr/bin/python3
cmake --build build/long
ctest --test-dir build/long --output-on-failure -L long
```

The regression suite of a milestone and of every earlier milestone can also be
run directly, without CTest. `--enabled-types` restricts the scalar types;
`--scalar-type` is accepted only together with `--case`. With the default
executable directory:

```bash
python3 tools/run-regression.py --milestone M11 --enabled-types binary64 --bin-dir build/release/bin
python3 tools/run-regression.py --case cc-li-rohf-binary128 --scalar-type binary32 --bin-dir build/release/bin
```

The first command includes the [M11 cases](../../regressions/M000011/README.md)
and all earlier milestones that list binary64. The
external comparisons ([CI](../verification/ci.md#external-ci),
[density matrices](../verification/rdm.md#external-rdm),
[coupled cluster](../verification/cc.md#external-cc)) are separate. No external chemistry package is needed to build, run or test MahoQC.

The rules of the regression suite are in
[`regressions/README.md`](../../regressions/README.md) and
[`docs/design/regression-harness.md`](../design/regression-harness.md).
[`tools/ci/run-ctest.sh`](../../tools/ci/run-ctest.sh) runs `ctest` and also
fails when a test is skipped, as CI does.
