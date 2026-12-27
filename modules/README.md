# Modules

One directory per module, created when the module's milestone starts. The
module list, the dependency rule, and the directory layout are defined in
[`docs/design/architecture.md`](../docs/design/architecture.md).

| Module | Milestone | Content |
| --- | --- | --- |
| [`core`](core) | M0 | Scalar types and their traits, `mahoqc::math`, decimal conversion, the numerical context, physical constants and unit conversion, error reporting |
| [`linalg`](linalg) | M0, M10 B | Containers and views (`Vector`, `Matrix`, `Tensor4`, `Vec3`), `multiply` and `symmetric_eigen` through BLAS, LAPACK, and MPLAPACK; [orthonormality in a metric](../docs/design/linear-algebra.md#metric-orthonormality); [linear solver for symmetric systems](../docs/design/linear-algebra.md#symmetric-solver) (M10 B, no user yet) |
| [`io`](io) | M0 | JSON reader and writer, SHA-256, the XYZ reader, the input document, the output document with provenance and error documents, side-car files |
| [`system`](system) | M1 | The element symbols, the validated molecule (nuclei, charge, multiplicity), the electron counts, the internuclear distance, the nuclear repulsion energy, and its gradient (M5 A); the rigid-motion vectors of a geometry and their orthonormalization (M5 C); isotope mass data and reader (M5 D) |
| [`gausslet`](gausslet) | G0, G1 | [One-dimensional gausslets](../docs/design/gausslet-integrals.md): certified line, coordinate map, mapped basis, one-body integrals, pair factors, Gaussian sum for the Coulomb kernel |
| [`gausslet_product`](gausslet_product) | G2 A, B | [Product basis of mapped gausslets](../docs/design/gausslet-product.md): plan of a molecule, factors of three axes, one-body operator, shifted inverse of the kinetic energy, two-index interaction, their error estimates, dense matrices on request |
| [`basis`](basis) | M2 | Gaussian shells: Cartesian and solid-harmonic orders, normalization, the Cartesian-to-solid-harmonic matrices, the embedded basis-set data and its reader, the basis of a molecule from the `basis` section |
| [`integrals`](integrals) | M2 | The Boys function and the thresholds of the range checks (part A); the molecular integrals follow; their nuclear derivatives (M5 A) |
| [`scf`](scf) | M3 A | Canonical overlap reduction, RHF energy and stationarity, and bounded DIIS; the public spin-Fock builder and the dropped overlap eigenvectors (M5 B); the public bordered DIIS system for a given Gram matrix (M9 A) |
| [`symmetry`](symmetry) | M4 A–B | Point groups, projected geometry, computed species and adapted AOs |
| [`frequencies`](frequencies) | M5 D | Method-independent finite-difference Hessian, branch checks, isotope mass resolution and projected harmonic modes; HF adapter in `scf_gradient` |
| [`optimization`](optimization) | M5 C | Method-independent geometry optimization: the energy-and-gradient provider interface, trust-region BFGS in Cartesian coordinates in the subspace without rigid motions (and with a symmetry constraint), convergence on forces and displacements |
| [`scf_gradient`](scf_gradient) | M5 B | Analytic RHF, UHF and ROHF nuclear gradients: the five terms of GRD-EQ-005, the energy-weighted density, the retained-space complement term with its gap gate, net force, torque and symmetry diagnostics; the Hartree–Fock adapter to `optimization` and the symmetry constraint of a working group (M5 C) |
| [`rdm`](rdm) | M8 A–D | [Reduced density matrices](../docs/design/rdm.md): packed container of orders 1 to 4 and its sizes, one-particle transition matrices, partial traces, spin sums, energy, total spin, natural orbitals and the matrices of the N-representability conditions, limits of the rounding checks, independent of the method that fills them |
| [`posthf`](posthf) | M6, M7, M9 A, M10 A0, A | [MP2](../docs/design/mp2.md) for RHF, UHF and ROHF: energies by spin component, bounded transformation of the AO integrals; the active-orbital integrals of `ci`; reference measurements and core selection, rank decision without text or limits of a method (M9 A); [common reference, amplitudes and unrelaxed densities](../docs/design/mp2-gradients.md) of the second-order energy (M10 A) |
| [`ci`](ci) | M7 A–E, M8 B–D | [Determinant CI](../docs/design/ci.md): orbital partition, spin strings, replacement tables and signs, CIS, CISD, CASCI and full-CI blocks, spin projection, Hamiltonian action, dense and Davidson roots and full-group labels; [density matrices](../docs/design/rdm.md) of orders 1 to 4 and one-particle transition matrices |
| [`cc`](cc) | M9 A–F | [Coupled cluster](../docs/design/cc.md): singles and doubles amplitudes, the contraction interface with tagged coefficients, its backend over the resident AO integrals, the residual and energy in spin blocks, the memory plan, the CCSD solver with DIIS, the closed-shell equations, the RHF, UHF and ROHF references with frozen core, the check of forbidden amplitudes, the triples correction and diagnostics |
