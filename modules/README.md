# Modules

One directory per module, created when the module's milestone starts. The
module list, the dependency rule, and the directory layout are defined in
[`docs/design/architecture.md`](../docs/design/architecture.md).

| Module | Milestone | Content |
| --- | --- | --- |
| [`core`](core) | M0 | Scalar types and their traits, `mahoqc::math`, decimal conversion, the numerical context, physical constants and unit conversion, error reporting |
| [`linalg`](linalg) | M0 | Containers and views (`Vector`, `Matrix`, `Tensor4`, `Vec3`), `multiply` and `symmetric_eigen` through BLAS, LAPACK, and MPLAPACK |
