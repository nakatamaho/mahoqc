# Design

Design documents map normative MahoQC mathematics to software: representations,
interfaces, ordering, and numerical strategy. They do not redefine the
mathematics in [`../formulation/`](../formulation/README.md).

- [`architecture.md`](architecture.md): modules, dependencies, scalar types,
  executables.
- [`scalar-types.md`](scalar-types.md): supported scalar types and the rules
  for templated code.
- [`linear-algebra.md`](linear-algebra.md): containers, views, index type, and
  back ends.
- [`units-and-constants.md`](units-and-constants.md): internal units, the
  constants set, and conversion factors.
- [`input-output-schema.md`](input-output-schema.md): the JSON input and output
  documents.
- [`side-car-format.md`](side-car-format.md): binary and text files for large
  arrays.
- [`runtime-model.md`](runtime-model.md): invocation, numerical context,
  threads, reproducibility, and error reporting.
- [`regression-harness.md`](regression-harness.md): regression files and the
  tools that run, compare, update, and migrate them.
- [`code-naming.md`](code-naming.md): mapping from notation to identifiers.
- [`system.md`](system.md): the `system` module and `mahoqc-system` (M1).
- [`basis.md`](basis.md): the `basis` module and the import of basis-set data
  (M2).
- [`integrals.md`](integrals.md): the `integrals` module, the Boys function,
  and `mahoqc-integrals` (M2).
- [`scf.md`](scf.md): the `scf` module and `mahoqc-scf`: RHF, UHF, ROHF,
  and DIIS (M3).
- [`symmetry.md`](symmetry.md): point-group detection, computed representations,
  adapted bases and symmetry-constrained SCF (M4).
- [`gradients.md`](gradients.md): the `scf_gradient`, `optimization` and
  `frequencies` modules, derivative integrals, Hartree–Fock gradients, geometry
  optimization and harmonic frequencies; `mahoqc-scf-gradient`, `mahoqc-optimize`,
  `mahoqc-frequencies` (M5 parts A–D).
- [`mp2.md`](mp2.md): symmetry-blocked transformation and MP2 energy,
  `posthf` and `mahoqc-mp2` (M6); its ROHF branch (M10, part A0; implemented).
- [`mp2-gradients.md`](mp2-gradients.md): common reference, amplitudes, densities, memory plan,
  orbital response, contraction and density matrices for MP2 gradients, `mahoqc-mp2-gradient`, and MP2 in
  `mahoqc-optimize` and `mahoqc-frequencies` (M10, parts A to E, implemented; [accepted by the owner](../verification/mp2-gradients.md#owner-acceptance), closed on 2026-12-30).
- [`ci.md`](ci.md): determinant CI, the `ci` module, `mahoqc-ci`, full-group
  labels and the integral-file converter `mahoqc-fcidump` (M7, reviewed and
  judged, accepted by the owner on 2026-12-23).
- [`rdm.md`](rdm.md): the `rdm` module, density matrices of CI roots and
  `ci.density` in `mahoqc-ci` (M8, accepted by the owner on 2026-12-23; part A
  implemented, reviewed and judged on 2026-12-23; parts B and C
  likewise; parts D, E and F implemented, reviewed and judged on 2026-12-24; closed on 2026-12-24).
- [`cc.md`](cc.md): the `cc` module, its contraction interface, solver and triples, and
  `mahoqc-cc` (M9; documents accepted by the owner on 2026-12-24; implemented, reviewed and judged, parts A to G and two later changes; closed on 2026-12-26).
- [`cc-gradients.md`](cc-gradients.md): multipliers, densities, derivative of the triples, response, memory plan and
  interfaces for CCSD and CCSD(T) gradients, `mahoqc-cc-gradient`, and both models in `mahoqc-optimize` and
  `mahoqc-frequencies` (M11, part A, reviewed, judged and accepted by the owner on 2026-12-30; parts B and C implemented, reviewed, judged and accepted by the owner on 2026-12-30; part D likewise; part E likewise, accepted on 2026-12-31; part F implemented on 2026-12-31, reviewed and judged on 2027-01-01, acceptance by the owner open; [closure record](../verification/cc-gradients.md#closure-run)).
- [`gausslet.md`](gausslet.md): uniform one-dimensional basis library,
  angle solver and precision contract (G0).
- [`gausslet-integrals.md`](gausslet-integrals.md): map, integrals, pair factors and
  Coulomb sum in the same module (G1).
- [`gausslet-product.md`](gausslet-product.md): product basis, factored operators and content of
  the matrix export in the module `gausslet_product` (G2; parts A, B and D implemented, part C is test code).
- [`gausslet-rhf.md`](gausslet-rhf.md): closed-shell Hartree–Fock in the module `gausslet_scf` (G3; parts A and B, Fock action, energy, error fields and the solver, implemented; the reference energies of part C, by two routes, the relaxation of part D and the shares of part E are test code).
- [`gausslet-executable.md`](gausslet-executable.md): `mahoqc-gausslet-scf`, the format of the exported
  Hamiltonian and the line data (G4, accepted; part A, line data and format, and part B, the program, implemented).
- [`gausslet-mp2.md`](gausslet-mp2.md): second-order energy in the module `gausslet_mp2` and its program (G5; parts A and B, virtual space, energy in it, step in the whole basis and arrays of the active space, and part C, `mahoqc-gausslet-mp2` with the reader of its reference, implemented; the references and measurements of part D are test code).
- [`gausslet-cc.md`](gausslet-cc.md): closed-shell CCSD of an active space by the module `cc`, and what the whole gausslet basis adds, in a module `gausslet_cc` with its program (G6, accepted; part A, the module, and part B, `mahoqc-gausslet-cc`, implemented; the references and measurements of part C are test code).
