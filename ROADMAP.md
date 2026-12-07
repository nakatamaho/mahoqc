# Roadmap

This file is the authority on milestone order. A milestone is started only when
the previous one meets its exit criteria, and work stays inside the scope of the
current milestone ([`AGENTS.md`](AGENTS.md), "Milestones and scope").

| ID | Milestone | Scope | Status |
| --- | --- | --- | --- |
| M0 | Foundations | Notation, units and constants, scalar types, linear-algebra layer, input and output schema, regression harness | In progress |
| M1 | System definition | Elements, geometry, charge and multiplicity, nuclear repulsion | Not started |
| M2 | PM6 | Slater-orbital overlaps, NDDO integrals, core-core terms, self-consistent field, energies | Not started |
| M3 | PM6 corrections | Dispersion and hydrogen-bond corrections | Not started |
| M4 | xTB | Extended tight-binding Hamiltonians and their dispersion models | Not started |
| M5 | Gaussian integrals | Boys function, overlap, kinetic, nuclear attraction, electron repulsion | Not started |
| M6 | Hartree-Fock | Restricted, unrestricted, and restricted open-shell SCF | Not started |
| M7 | Density functional theory | Numerical grids, exchange-correlation functionals, density fitting | Not started |
| M8 | Post-Hartree-Fock | Perturbation theory and coupled-cluster methods | Not started |
| M9 | Periodic systems | Lattice sums, Brillouin-zone sampling | Not started |
| M10 | Relativistic methods | Two- and four-component Hamiltonians | Not started |

## Exit criteria for every milestone

1. Permitted references are identified and their metadata verified in
   [`docs/references/bibliography.md`](docs/references/bibliography.md).
2. Derivations and normative formulations exist, with registered equation IDs.
3. Design documents exist for the modules involved.
4. The implementation follows the formulation and compiles for every supported
   scalar type.
5. Verification evidence is recorded under `docs/verification/`.
6. The milestone's regression list under
   [`regression/milestones/`](regression/README.md) passes, together with the
   lists of all earlier milestones.
7. [`docs/provenance/derivation-map.md`](docs/provenance/derivation-map.md) is
   updated.

## Agreement with external programs for parametrized methods

For PM6 and xTB the publications may leave details undetermined, and the
source-independence policy excludes reading another program to settle them. The
level of agreement with black-box results that these milestones must reach is
therefore not fixed in advance. It is set after the first comparison data
exists, recorded here with its justification, and not relaxed afterwards to make
a disagreement disappear.

## M0 work items

- Units and constants specification: CODATA release, single definition site.
- Scalar-type specification: supported types, literal rules, threshold rules.
- Linear-algebra layer: containers, storage order, BLAS/LAPACK dispatch.
- Input and output schema: JSON structure, versioning, provenance block, binary
  side-car files.
- Regression harness: file formats, comparison rules, migration tool.
