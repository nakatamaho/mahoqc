# Applications

Command-line executables, one per module, named `mahoqc-<module>`. How to
run them is described in the [user manual](../docs/manual/README.md), one
page per executable. Each reads a
JSON document and writes a JSON document to standard output; see
[`docs/design/architecture.md`](../docs/design/architecture.md).

Each executable has its own directory, `apps/<module>/`, holding `main.cpp`,
its `CMakeLists.txt`, and its tests under `tests/`. The CMake target is the
executable name, so that the regression harness finds it
([`docs/design/regression-harness.md`](../docs/design/regression-harness.md)).
The tests of an executable run it as a separate process on input documents
and check its output documents and exit status.

Headers shared by several executables live in `apps/common/`: the basis and
symmetry input helpers, and the M3/M4 SCF driver
([`scf_driver.hpp`](common/scf_driver.hpp) with
[`scf_calculate.hpp`](common/scf_calculate.hpp)) on which `mahoqc-scf`,
`mahoqc-scf-gradient`, `mahoqc-optimize`, `mahoqc-frequencies`, `mahoqc-mp2` and `mahoqc-mp2-gradient` are built.
`mahoqc-ci`, `mahoqc-cc` and `mahoqc-cc-gradient` also use that driver. What the gradients of all methods of correlation share is in [`correlated_run.hpp`](common/correlated_run.hpp); [`cc_gradient.hpp`](common/cc_gradient.hpp) has the [function](../docs/design/cc-gradients.md#cc-run) for CCSD and CCSD(T) that `mahoqc-cc-gradient` calls. [`mp2_gradient.hpp`](common/mp2_gradient.hpp) has the
[function](../docs/design/mp2-gradients.md#mp2-gradient-run) that `mahoqc-mp2-gradient` calls, and [`mp2_path.hpp`](common/mp2_path.hpp) and [`cc_path.hpp`](common/cc_path.hpp) make both the [method of an optimization or a Hessian](../docs/design/mp2-gradients.md#path-evaluator) (M10 part E, M11 part F) by the neutral [`correlated_path.hpp`](common/correlated_path.hpp). `mahoqc-optimize` and `mahoqc-frequencies` see a method through [`path_program.hpp`](common/path_program.hpp); [`mp2_path_program.hpp`](common/mp2_path_program.hpp) and [`cc_path_program.hpp`](common/cc_path_program.hpp) read its input and write its records. Members of the output that two programs share are written by
[`mp2_report.hpp`](common/mp2_report.hpp), [`cc_input.hpp`](common/cc_input.hpp), [`cc_report.hpp`](common/cc_report.hpp), [`cc_gradient_input.hpp`](common/cc_gradient_input.hpp), [`cc_gradient_report.hpp`](common/cc_gradient_report.hpp), [`correlated_report.hpp`](common/correlated_report.hpp), [`density_files.hpp`](common/density_files.hpp), [`gradient_report.hpp`](common/gradient_report.hpp) and [`reference_checks.hpp`](common/reference_checks.hpp); files that get their names only when all of them are complete, and then one by one, go through [`staged_files.hpp`](common/staged_files.hpp). For [`mahoqc-gausslet-scf`](gausslet_scf) of the gausslet line (G4), [`gausslet_line.hpp`](common/gausslet_line.hpp) makes a line from
[data](../modules/gausslet/data/README.md) that are built into the program (target `mahoqc_gausslet_lines`), and [`gausslet_data.hpp`](common/gausslet_data.hpp) writes and reads
the [exported Hamiltonian](../docs/design/gausslet-executable.md#format). [`gausslet_reference.hpp`](common/gausslet_reference.hpp) reads and checks a whole output of that program as the [reference](../docs/design/gausslet-mp2.md#reference) of [`mahoqc-gausslet-mp2`](gausslet_mp2) (G5), and [`gausslet_program.hpp`](common/gausslet_program.hpp) has what the programs of the line share. [`mahoqc-gausslet-cc`](gausslet_cc) (G6) reads both outputs, that of `mahoqc-gausslet-mp2` with [`space.hpp`](gausslet_cc/space.hpp). The `mahoqc-fcidump` converter consumes
saved CI output; its joint round-trip tests live under `ci/tests/`.

Every main program first calls `answer_version` of [`version.hpp`](common/version.hpp),
which answers [`--version`](../docs/design/runtime-model.md#version-option); the test of
`common/tests/` fails for an executable that does not. A new executable is registered
with `mahoqc_add_executable_target` in its `CMakeLists.txt`.

The executables are built into `<build>/bin/` and installed into
`<prefix>/bin/` (more precisely `CMAKE_INSTALL_BINDIR`), next to the
basis-set data directory `<build>/share/mahoqc/basis/bse/` or
`<prefix>/share/mahoqc/basis/bse/` that `mahoqc-integrals`, `mahoqc-scf`, `mahoqc-symmetry`, `mahoqc-scf-gradient`, `mahoqc-optimize`, `mahoqc-frequencies`, `mahoqc-mp2`, `mahoqc-mp2-gradient`, `mahoqc-ci`, `mahoqc-cc` and `mahoqc-cc-gradient` read
([`docs/design/architecture.md`](../docs/design/architecture.md#build-and-install-layout)):

```bash
cmake --build build/dev
build/dev/bin/mahoqc-integrals input.json
cmake --install build/dev --prefix <prefix>
```

| Executable | Module | Milestone | Design | Manual |
| --- | --- | --- | --- | --- |
| [`mahoqc-system`](system/main.cpp) | `system` | M1 | [`system.md`](../docs/design/system.md) ("The executable `mahoqc-system`") | [`mahoqc-system.md`](../docs/manual/mahoqc-system.md) |
| [`mahoqc-integrals`](integrals/main.cpp) | `integrals` | M2 | [`integrals.md`](../docs/design/integrals.md) ("The executable `mahoqc-integrals`") | [`mahoqc-integrals.md`](../docs/manual/mahoqc-integrals.md) |
| [`mahoqc-scf`](scf/main.cpp) | `scf` | M3, M4 C | [`scf.md`](../docs/design/scf.md) (RHF/UHF/ROHF, DIIS, restart, symmetry) | [`mahoqc-scf.md`](../docs/manual/mahoqc-scf.md) |
| [`mahoqc-symmetry`](symmetry/main.cpp) | `symmetry` | M4 A–B | [`symmetry.md`](../docs/design/symmetry.md) (geometry, species and optional AO adaptation) | [`mahoqc-symmetry.md`](../docs/manual/mahoqc-symmetry.md) |
| [`mahoqc-scf-gradient`](scf_gradient/main.cpp) | `scf_gradient` | M5 B | [`gradients.md`](../docs/design/gradients.md#executables) (the M3 SCF followed by the analytic RHF, UHF or ROHF gradient) | [`mahoqc-scf-gradient.md`](../docs/manual/mahoqc-scf-gradient.md) |
| [`mahoqc-frequencies`](frequencies/main.cpp) | `frequencies` | M5 D | [Hessian and harmonic analysis](../docs/design/gradients.md#hessian-and-frequencies) | [Manual](../docs/manual/mahoqc-frequencies.md) |
| [`mahoqc-mp2`](mp2/main.cpp) | `posthf` | M6 D, M10 A0 | [Conventional MP2](../docs/design/mp2.md) | [Manual](../docs/manual/mahoqc-mp2.md) |
| [`mahoqc-mp2-gradient`](mp2_gradient/main.cpp) | `posthf`, `response_gradient`, `scf_gradient` | M10 D | [MP2 gradients](../docs/design/mp2-gradients.md#mp2-gradient-program) | [Manual](../docs/manual/mahoqc-mp2-gradient.md) |
| [`mahoqc-ci`](ci/main.cpp) | `ci` | M7 F | [Configuration interaction](../docs/design/ci.md) | [Manual](../docs/manual/mahoqc-ci.md) |
| [`mahoqc-cc`](cc/main.cpp) | `cc` | M9 F | [Coupled cluster](../docs/design/cc.md#executable-contract) | [Manual](../docs/manual/mahoqc-cc.md) |
| [`mahoqc-cc-gradient`](cc_gradient/main.cpp) | `cc`, `response_gradient`, `scf_gradient` | M11 E | [Coupled-cluster gradients](../docs/design/cc-gradients.md#program) | [Manual](../docs/manual/mahoqc-cc-gradient.md) |
| [`mahoqc-gausslet-scf`](gausslet_scf/main.cpp) | `gausslet_scf` | G4 B | [Gausslet program](../docs/design/gausslet-executable.md) | [Manual](../docs/manual/mahoqc-gausslet-scf.md) |
| [`mahoqc-gausslet-mp2`](gausslet_mp2/main.cpp) | `gausslet_mp2` | G5 C | [Gausslet MP2](../docs/design/gausslet-mp2.md#program) | [Manual](../docs/manual/mahoqc-gausslet-mp2.md) |
| [`mahoqc-gausslet-cc`](gausslet_cc/main.cpp) | `gausslet_cc` | G6 B | [Gausslet coupled cluster](../docs/design/gausslet-cc.md#program) | [Manual](../docs/manual/mahoqc-gausslet-cc.md) |
| [`mahoqc-fcidump`](fcidump/main.cpp) | Converter | M7 F | [Integral export](../docs/design/ci.md#integral-file-converter) | [Manual](../docs/manual/mahoqc-fcidump.md) |
| [`mahoqc-optimize`](optimize/main.cpp) | `optimization` | M5 C | [`gradients.md`](../docs/design/gradients.md#optimizer) (the M3 SCF at the start, then trust-region BFGS with analytic Hartree–Fock gradients) | [`mahoqc-optimize.md`](../docs/manual/mahoqc-optimize.md) |
