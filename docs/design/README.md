# Design

Design documents map normative MahoQC mathematics to software: representations,
interfaces, ordering, and numerical strategy. They do not redefine the
mathematics in [`../formulation/`](../formulation/README.md).

- [`architecture.md`](architecture.md): modules, dependencies, scalar types,
  executables.
- [`scalar-types.md`](scalar-types.md): supported scalar types and the rules
  for templated code (draft).
- [`linear-algebra.md`](linear-algebra.md): containers, views, index type, and
  back ends (draft).
- [`units-and-constants.md`](units-and-constants.md): internal units, the
  constants set, and conversion factors (draft).
- [`input-output-schema.md`](input-output-schema.md): the JSON input and output
  documents (draft).
- [`side-car-format.md`](side-car-format.md): binary and text files for large
  arrays (draft).
- [`runtime-model.md`](runtime-model.md): invocation, numerical context,
  threads, reproducibility, and error reporting (draft).
- [`regression-harness.md`](regression-harness.md): regression files and the
  tools that run, compare, update, and migrate them (draft).
- [`code-naming.md`](code-naming.md): mapping from notation to identifiers.
- [`system.md`](system.md): the `system` module and `mahoqc-system` (draft,
  M1).
