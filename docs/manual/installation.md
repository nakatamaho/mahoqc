# Installation

Verified at M5 part A (commit `bb48440`, 2026-12-14): the Release build with
all four scalar types, `cmake --preset dev` (configure), the install, the
label list, `ctest -L M1` and the `run-regression.py` commands were run for
this manual. The long checks take hours and were not rerun; their commands are
those of the repository [README](../../README.md). Updated at M5 part B
(working tree of part B on commit `4e5bdf0`, 2026-12-14): the executable
`mahoqc-scf-gradient` and the label `scf_gradient`, checked in a Clang Release
build of that tree (`ctest -N -L scf_gradient`). Updated at M5 part C
(working tree of part C on commit `0b78ec5`, 2026-12-14): the executable
`mahoqc-optimize` and the label `optimization`, checked in a Release build of
that tree (`ctest -N -L optimization`).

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
| C++20 compiler: GCC or Clang | Everything | Clang cannot build `binary128`; the full configuration uses GCC |
| CMake 3.25 or later, a build tool (Ninja for the presets) | Everything | `CMakePresets.json` uses the Ninja generator |
| BLAS and LAPACK with 64-bit integers (ILP64) | Everything | For example OpenBLAS built for ILP64, `libopenblas64-pthread-dev` on Debian and Ubuntu. A configure-time probe fails when the library reads 32-bit integers. A library other than OpenBLAS has no thread control and must be declared serial with `-DMAHOQC_BLAS_SERIAL=ON` |
| MPLAPACK at commit `f1575f6`, with GMP, MPFR and MPC | `binary128` and `mpfr` | Built by [`tools/ci/build-mplapack.sh`](../../tools/ci/build-mplapack.sh) (about half an hour on six cores); see the [README](../../README.md) |
| `jq` (optional) | The commands of [Getting started](getting-started.md) | Any JSON tool works; the pages use `jq` to edit and read documents |
| Python 3 with SymPy and mpmath | The tests, not the executables | MahoQC itself contains no Python. Without Python the repository checks and the regression suite are not registered; without SymPy the symbolic tests are skipped; without mpmath the M4 tests fail |

The executables need nothing at run time except the shared libraries they were
linked with and the basis-set data directory installed next to them
([Basis-set data](#basis-set-data)).

<a id="configure-and-build"></a>
## Configure and build

The developer preset builds a Debug configuration with `binary32` and
`binary64` in `build/dev`:

```bash
cmake --preset dev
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
`provenance.libraries.mplapack` of every output document
([Outputs](outputs.md#provenance)). Without it the label is `unknown`.

<a id="cmake-options"></a>
### CMake options

| Option | Default | Effect |
| --- | --- | --- |
| `MAHOQC_ENABLE_BINARY128` | `OFF` | Build the `binary128` scalar type. Requires GCC and MPLAPACK; configuration fails with another compiler |
| `MAHOQC_ENABLE_MPFR` | `OFF` | Build the `mpfr` scalar type. Requires MPLAPACK (`find_package(mplapack)`) |
| `MAHOQC_MPLAPACK_REVISION` | `unknown` | The MPLAPACK source revision recorded in the provenance of every output |
| `MAHOQC_BLAS_SERIAL` | `OFF` | Declare a BLAS without thread control serial; `numerics.threads` above 1 is then refused |
| `MAHOQC_ENABLE_LONG_TESTS` | `OFF` | Register the long checks, CTest label `long` |
| `MAHOQC_ENABLE_SANITIZERS` | `OFF` | AddressSanitizer and UndefinedBehaviorSanitizer (used by the `dev-sanitizers` preset) |
| `CMAKE_INSTALL_BINDIR`, `CMAKE_INSTALL_DATADIR` | `bin`, `share` | Must be relative and without `..`; `BUILD_SHARED_LIBS` must stay off, so that an installed tree can be moved as a whole |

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

The build tree has the layout of an installed tree:

| Path | Content |
| --- | --- |
| `<build>/bin/mahoqc-system`, `mahoqc-integrals`, `mahoqc-scf`, `mahoqc-symmetry`, `mahoqc-scf-gradient`, `mahoqc-optimize`, `mahoqc-frequencies` | The executables |
| `<build>/share/mahoqc/isotopes/` | Neutral-atom isotope data, provenance and AME2020 CC BY 3.0 notice |
| `<build>/share/mahoqc/basis/bse/` | The basis-set data directory, a mirror of `modules/basis/data/bse/` |

`cmake --install <build> --prefix <prefix>` installs the executables into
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
2. otherwise `../share/mahoqc/basis/bse` relative to the directory of the
   running executable (read from `/proc/self/exe`).

There is no fallback. A run with inline shells never looks for the directory.
The directory used is recorded in `run.data_directory` of the output, and the
files read in `provenance.data_files` ([Outputs](outputs.md#provenance)). The
basis sets of the data directory at this revision are listed under
[`mahoqc-integrals`](mahoqc-integrals.md#basis-sets).

### Isotope data

[`mahoqc-frequencies`](mahoqc-frequencies.md) finds `most-abundant-isotopes.json`
relative to the executable in the same way, independently of basis lookup.
`MAHOQC_ISOTOPE_DATA_DIR` overrides the isotope directory with an absolute
path. No lookup is made if every atom has an explicit mass. The installed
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
| `M0` … `M5` | The tests of one milestone (module tests, symbolic verification, regression cases, samples) |
| `core`, `linalg`, `io`, `system`, `basis`, `integrals`, `scf`, `symmetry`, `scf_gradient`, `optimization`, `frequencies` | The tests of one module (`optimization` also labels the tests of `mahoqc-optimize`) |
| `symbolic` | The symbolic verification of the derivations ([`tools/symbolic/`](../../tools/symbolic/verify_system.py)) |
| `regression` | The regression cases (`regression:<case>:<scalar tag>`) and the check of their files |
| `fast`, `slow` | The speed class of a regression case: `slow` runs longer than 10 s of CPU time in a Release build |
| `expected-error` | Regression cases whose specification is an error document |
| `samples` | The validation of every sample input (`sample:<sample>`) and the check of the samples directory |
| `oracle` | The self-checks of the independent integral oracles (long) |
| `long` | Checks that take minutes to hours; registered only with `-DMAHOQC_ENABLE_LONG_TESTS=ON` |

A regression case is registered once per scalar type that the build enables
and the case lists; the scalar tags are `binary32`, `binary64`, `binary128`
and `mpfr-256`. The long checks are run with:

```bash
cmake -S . -B build/long -DMAHOQC_ENABLE_LONG_TESTS=ON
cmake --build build/long
ctest --test-dir build/long --output-on-failure -L long
```

The regression suite of a milestone and of every earlier milestone can also be
run directly, without CTest. `--enabled-types` restricts the scalar types;
`--scalar-type` is accepted only together with `--case`:

```bash
python3 tools/run-regression.py --milestone M4 --enabled-types binary64 --bin-dir build/release/bin
python3 tools/run-regression.py --case scf-rhf-water-sto3g --scalar-type binary32 --bin-dir build/release/bin
```

The first command ran 50 cases in about 25 s of CPU time for this manual.

The rules of the regression suite are in
[`regressions/README.md`](../../regressions/README.md) and
[`docs/design/regression-harness.md`](../design/regression-harness.md).
[`tools/ci/run-ctest.sh`](../../tools/ci/run-ctest.sh) runs `ctest` and also
fails when a test is skipped, as CI does.
