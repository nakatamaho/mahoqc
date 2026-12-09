# Applications

Command-line executables, one per module, named `mahoqc-<module>`. Each reads a
JSON document and writes a JSON document to standard output; see
[`docs/design/architecture.md`](../docs/design/architecture.md).

Each executable has its own directory, `apps/<module>/`, holding `main.cpp`,
its `CMakeLists.txt`, and its tests under `tests/`. The CMake target is the
executable name, so that the regression harness finds it
([`docs/design/regression-harness.md`](../docs/design/regression-harness.md)).
The tests of an executable run it as a separate process on input documents
and check its output documents and exit status.

| Executable | Module | Milestone | Design |
| --- | --- | --- | --- |
| [`mahoqc-system`](system/main.cpp) | `system` | M1 | [`system.md`](../docs/design/system.md) ("The executable `mahoqc-system`") |
| [`mahoqc-integrals`](integrals/main.cpp) | `integrals` | M2 | [`integrals.md`](../docs/design/integrals.md) ("The executable `mahoqc-integrals`") |
