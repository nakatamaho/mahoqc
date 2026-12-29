# MahoQC

MahoQC is an **equation-first, source-independent quantum chemistry program**
written in C++20.

Every method is derived in the documentation before it is implemented, every
equation has a permanent identifier, and every implementation is traceable from
published literature through derivation, formulation, design, and independent
verification. Source code from other quantum chemistry programs is not used as
an implementation reference; see the
[source-independence policy](SOURCE_INDEPENDENCE.md).

To run MahoQC, read the [user manual](docs/manual/README.md): installation,
a worked example, and one page per executable with every input key, output
member, error, and the equations and sources behind each feature.

## Status

The repository was restarted from a blank slate on 2026-12-07. Milestones M0
(foundations), M1 (system definition), M2 (Gaussian basis and integrals), M3
(Hartree-Fock), M4 (point-group symmetry), M5 (Hartree-Fock
gradients, geometry optimization, frequencies), M6 (conventional
[MP2 transformation and energy](docs/design/mp2.md)), M7
([configuration interaction](docs/design/ci.md)), M8
([reduced density matrices](docs/design/rdm.md)) and M9
([CCSD and CCSD(T)](docs/design/cc.md)) are done. [CI](docs/manual/mahoqc-ci.md) and
[FCIDUMP export](docs/manual/mahoqc-fcidump.md) are implemented;
see the [M7 examples](samples/M000007/README.md) and
[verification record](docs/verification/ci.md). `mahoqc-ci` also gives
density matrices of orders 1 to 4, transition matrices and N-representability
conditions (`ci.density`); see the [M8 examples](samples/M000008/README.md) and [verification record](docs/verification/rdm.md). [`mahoqc-cc`](docs/manual/mahoqc-cc.md)
gives CCSD and CCSD(T) energies for RHF, UHF and ROHF references; see the [M9 examples](samples/M000009/README.md) and [verification record](docs/verification/cc.md).
M10 ([MP2 gradients](ROADMAP.md#m10-parts)) is in progress: proposed documents and symbolic programs exist for all parts. Six parts are implemented, and of a seventh the programs: A0, the second-order energy of an ROHF determinant in [`mahoqc-mp2`](docs/manual/mahoqc-mp2.md#rohf-second-order-energy) ([examples](samples/M000010/README.md)), and, in the library only, A, the [unrelaxed densities](docs/design/mp2-gradients.md#densities), B, the [orbital response](docs/design/mp2-gradients.md#response) of RHF and UHF with its [linear solver](docs/design/linear-algebra.md#symmetric-solver), and B2, the [response of ROHF](docs/design/mp2-gradients.md#rohf-response). For part C, the gradient, the [code](docs/design/mp2-gradients.md#contraction) exists in the library and agrees with an [independent verifier](docs/verification/mp2-gradients.md#oracle-c) and with [differences of energies](docs/verification/mp2-gradients.md#part-c-step-2); it also agrees with [another program](docs/verification/mp2-gradients.md#part-d-step-3), and the owner [accepted](docs/verification/mp2-gradients.md#part-d-acceptance) it on 2026-12-29. For part D, the [density matrices](docs/design/mp2-gradients.md#density-matrices) of orders one and two, the library code exists and agrees with an [independent verifier](docs/verification/mp2-gradients.md#oracle-d) and with [derivatives of the energy](docs/verification/mp2-gradients.md#part-d-results); the program [`mahoqc-mp2-gradient`](docs/manual/mahoqc-mp2-gradient.md) gives gradient and matrices for RHF, UHF and ROHF at one geometry ([results of its tests](docs/verification/mp2-gradients.md#part-d-step-2)). For part E, optimization and frequencies with MP2, [`mahoqc-optimize`](docs/manual/mahoqc-optimize.md#optimization-with-mp2) and [`mahoqc-frequencies`](docs/manual/mahoqc-frequencies.md#frequencies-with-mp2) accept `method.correlation: "mp2"` ([results of the tests](docs/verification/mp2-gradients.md#part-e-step-2)); Hessians and optimized geometries agree with [energies of 512 bits and with another program](docs/verification/mp2-gradients.md#part-e-step-3); one additional condition on the numbers of that program is missed, an [exception accepted by the owner](docs/verification/mp2-gradients.md#part-e-step-3-decisions); the acceptance of optimization and frequencies with MP2 is open.
Every executable prints its version with `--version`. The order of work is defined in
[`ROADMAP.md`](ROADMAP.md), and [`HISTORY.md`](HISTORY.md) records when each
milestone started and finished.

The `gausslet` branch carries the separate [Gausslet line](ROADMAP.md#gausslet-line), starting
with G0, the uniform one-dimensional basis library, which is complete. In G4, which is in progress,
[`mahoqc-gausslet-scf`](docs/manual/mahoqc-gausslet-scf.md) solves closed-shell Hartree–Fock in such a basis.

## Design in brief

- The scalar type is a template parameter, from binary32 to multiple precision.
- BLAS and LAPACK are called directly through a thin MahoQC layer.
- Hartree atomic units are used internally; other units exist only at the input
  and output boundary.
- The program is a set of modules with one-directional dependencies. Each module
  is a library and has a small executable that reads JSON and writes JSON; large
  arrays go to binary side-car files.
- Regression inputs and reference results are organised per milestone under
  [`regressions/`](regressions/README.md), and example inputs for users under
  [`samples/`](samples/README.md); milestone M0 is the directory `M000000`.

The software architecture is described in
[`docs/design/architecture.md`](docs/design/architecture.md).

## Repository layout

| Path | Content |
| --- | --- |
| [`AGENTS.md`](AGENTS.md) | Development rules for human and AI-assisted work |
| [`SOURCE_INDEPENDENCE.md`](SOURCE_INDEPENDENCE.md) | Normative source-independence policy |
| [`ROADMAP.md`](ROADMAP.md) | Milestones and their order |
| [`HISTORY.md`](HISTORY.md) | Start and end of the repository and of each milestone |
| [`docs/`](docs/README.md) | User manual, notes, derivations, formulation, design, verification, references, provenance |
| [`modules/`](modules/README.md) | One directory per module: headers, sources, tests |
| [`apps/`](apps/README.md) | Command-line executables, one per module |
| [`regressions/`](regressions/README.md) | Shared molecules and one directory of cases per milestone (`M000000` for M0) |
| [`samples/`](samples/README.md) | Example inputs for users, one directory per milestone |
| [`tests/`](tests/README.md) | Tests of the repository tools |
| `tools/` | Policy, equation-ID, link, math-rendering, and user-manual checkers; test-value generators under `tools/reference/`; symbolic verification under `tools/symbolic/`; CI scripts under `tools/ci/` |

## Checks

The build requires a C++20 compiler, CMake 3.25 or later, and BLAS and LAPACK
with 64-bit integers (ILP64), for example OpenBLAS built for ILP64
(`libopenblas64-pthread-dev` on Debian and Ubuntu). At configure time a probe
calls the BLAS and LAPACK routines MahoQC uses through the libraries found, and
configuration fails when any of them reads 32-bit integers
([`docs/design/linear-algebra.md`](docs/design/linear-algebra.md#index-type)).
A library other than OpenBLAS, which offers no `openblas_set_num_threads`, must
be serial and declared so with `-DMAHOQC_BLAS_SERIAL=ON`; otherwise setting the
number of back-end threads fails at run time.

```bash
cmake --preset dev
cmake --build --preset dev
ctest --test-dir build/dev --output-on-failure
```

The long checks, the self-checks of the integral oracles (the full one takes
most of an hour), the Boys function on the full grid of its plan (whose
references take most of an hour to generate), the whole binary32 adequacy
series, the extended symbolic verification of CI and CC, and the published
ROHF second-order energy of Li3, carry the CTest label `long` and are registered only in a
build configured with `-DMAHOQC_ENABLE_LONG_TESTS=ON` (default `OFF`), so the
commands above stay fast. They are run before pushes and at milestone
checkpoints, and weekly in CI
([`docs/verification/README.md`](docs/verification/README.md#test-run-time)):

```bash
cmake -S . -B build/long -DMAHOQC_ENABLE_LONG_TESTS=ON
ctest --test-dir build/long --output-on-failure -L long
```

The repository checks, the tests of the executables, and the regression suite
need Python 3, and the symbolic verification
([`tools/symbolic/`](tools/symbolic/verify_system.py)) needs SymPy
(`python3-sympy` on Debian and Ubuntu); without SymPy that test is reported as
skipped. **Registered M4 tests require mpmath** (`python3-mpmath` on Debian
and Ubuntu); they do not skip if it is missing. Select an interpreter with
both packages at configure time, for example
`-DPython3_EXECUTABLE=/usr/bin/python3`, as CI does. The test-value generators
under `tools/reference/` need mpmath, and the large binary32 series of
`system-test-values.py --large-header` also numpy; they are run by hand, and
their output is checked in.

This builds the `binary32` and `binary64` scalar types. A milestone is verified
in the full configuration, which also builds `binary128` and `mpfr`
([`docs/design/scalar-types.md`](docs/design/scalar-types.md)). It needs GCC
for both MahoQC and MPLAPACK, the GMP, MPFR, and MPC development files
(`libgmp-dev`, `libmpfr-dev`, `libmpc-dev`), and the pinned MPLAPACK
([`docs/design/architecture.md`](docs/design/architecture.md#external-numerical-dependencies)).
[`tools/ci/build-mplapack.sh`](tools/ci/build-mplapack.sh) downloads, verifies,
builds, and installs MPLAPACK into an empty prefix with GCC (`CC` and `CXX`, if
set, must name GCC) and writes a build manifest,
`share/mplapack/mahoqc-build-manifest`, into it. The optional second argument
is the work directory; it must be empty and needs about 1.5 GB, and without it
a temporary directory is used and removed. The build took 36 minutes on six
cores. `build-mplapack.sh --check PREFIX` checks an installation and its
manifest, and the MPLAPACK revision passed to MahoQC is read from the manifest:

```bash
tools/ci/build-mplapack.sh "$HOME/opt/mplapack" "$HOME/tmp/mplapack-work"
tools/ci/build-mplapack.sh --check "$HOME/opt/mplapack"
revision="$(sed -n 's/^mplapack_commit_short=//p' \
  "$HOME/opt/mplapack/share/mplapack/mahoqc-build-manifest")"
CC=gcc CXX=g++ cmake -S . -B build/full -DCMAKE_BUILD_TYPE=Debug \
  -DMAHOQC_ENABLE_SANITIZERS=ON \
  -DMAHOQC_ENABLE_BINARY128=ON -DMAHOQC_ENABLE_MPFR=ON \
  -DMAHOQC_MPLAPACK_REVISION="$revision" \
  -DCMAKE_PREFIX_PATH="$HOME/opt/mplapack"
cmake --build build/full --parallel
tools/ci/run-ctest.sh --require repository-policy build/full
```

[`tools/ci/run-ctest.sh`](tools/ci/run-ctest.sh) runs `ctest` and also fails
when a test is skipped, for example a hostile-locale test when the
`de_DE.UTF-8` locale is not installed
([`docs/verification/README.md`](docs/verification/README.md)). On Debian and
Ubuntu the locale is generated with `sudo locale-gen de_DE.UTF-8` (package
`locales`). Without root access, compile it into a directory of your own and
point `LOCPATH` at that directory while the tests run:

```bash
mkdir -p "$HOME/.local/locale"
localedef -i de_DE -f UTF-8 "$HOME/.local/locale/de_DE.UTF-8"
LOCPATH="$HOME/.local/locale" tools/ci/run-ctest.sh --require repository-policy build/full
```

CI ([`.github/workflows/ci.yml`](.github/workflows/ci.yml)) runs the default
configuration and the full configuration in Debug with sanitizers and in Release,
all with GCC. It runs for pull requests and, started
by hand, when a part of a milestone is complete, not for every push to `main`. A
separate job, run by hand and weekly, runs the long checks.

MahoQC is distributed under the [BSD-2-Clause license](LICENSE). The bundled
AME2020 masses have separate [CC BY 3.0 attribution and terms](modules/system/data/isotopes/NOTICE.txt).
Read
[`AGENTS.md`](AGENTS.md) and [`CONTRIBUTING.md`](CONTRIBUTING.md) before
proposing work.
