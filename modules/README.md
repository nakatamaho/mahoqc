# Modules

One directory per module, created when the module's milestone starts. The
module list, the dependency rule, and the directory layout are defined in
[`docs/design/architecture.md`](../docs/design/architecture.md).

| Module | Milestone | Content |
| --- | --- | --- |
| [`core`](core) | M0 | Scalar types and their traits, `mahoqc::math`, decimal conversion, the numerical context, physical constants and unit conversion, error reporting |
| [`linalg`](linalg) | M0 | Containers and views (`Vector`, `Matrix`, `Tensor4`, `Vec3`), `multiply` and `symmetric_eigen` through BLAS, LAPACK, and MPLAPACK |
| [`io`](io) | M0 | JSON reader and writer, SHA-256, the XYZ reader, the input document, the output document with provenance and error documents, side-car files |
| [`system`](system) | M1 | The element symbols, the validated molecule (nuclei, charge, multiplicity), the electron counts, the internuclear distance, and the nuclear repulsion energy |
