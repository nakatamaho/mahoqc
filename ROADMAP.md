# Roadmap

This file is the authority on milestone order. A milestone is started only when
the previous one meets its exit criteria, and work stays inside the scope of the
current milestone ([`AGENTS.md`](AGENTS.md), "Milestones and scope").

| ID | Milestone | Scope | Status |
| --- | --- | --- | --- |
| M0 | Foundations | Notation, units and constants, scalar types, linear-algebra layer, input and output schema, regression harness | Done |
| M1 | System definition | Elements, geometry, charge and multiplicity, nuclear repulsion | Done |
| M2 | Gaussian basis and integrals | Basis functions, Boys function, overlap, kinetic, nuclear attraction, electron repulsion | In progress |
| M3 | Hartree-Fock | Self-consistent field and convergence acceleration: restricted (RHF) first, then unrestricted (UHF) and restricted open-shell (ROHF) | Not started |
| M4 | Hartree-Fock gradients, geometry optimization, frequencies | Derivative integrals, analytic Hartree-Fock gradients (RHF, UHF, ROHF), geometry optimization, harmonic frequencies from finite differences of analytic gradients | Not started |
| M5 | MP2 | Integral transformation and second-order perturbation energy | Not started |
| M6 | Configuration interaction | Determinant-based CI: CIS (excited states), CISD, CASCI, and full CI | Not started |
| M7 | Reduced density matrices | 1- to 4-particle reduced density matrices from CI wave functions, with checks of contraction, symmetry, N-representability conditions, and the energy recomputed from them | Not started |
| M8 | CCSD and CCSD(T) | Coupled-cluster singles and doubles on a Hartree-Fock reference, verified against full CI, and the perturbative triples correction (T) | Not started |
| M9 | MP2 gradients | Analytic MP2 gradients (relaxed densities and the response equations they need), with geometry optimization and frequencies through the M4 machinery; MP2 reduced density matrices | Not started |
| M10 | CCSD and CCSD(T) gradients | Analytic CCSD and CCSD(T) gradients (Lambda equations, the triples contributions, and relaxed densities), with geometry optimization and frequencies through the M4 machinery; CCSD and CCSD(T) reduced density matrices | Not started |
| M11 | PM6 | Slater-orbital overlaps, NDDO integrals, core-core terms, energies | Not started |
| M12 | PM6 corrections | Dispersion and hydrogen-bond corrections to PM6: PM6-DH2 and PM6-D3H4 | Not started |
| M13 | PM7 | The PM7 method | Not started |
| M14 | xTB | Extended tight-binding methods GFN2-xTB and g-xTB, with their dispersion models | Not started |
| M15 | Semi-empirical gradients | Analytic gradients of PM6, PM6-DH2, PM6-D3H4, PM7, GFN2-xTB and g-xTB, with geometry optimization and frequencies through the M4 machinery | Not started |
| M16 | Density functional theory | Numerical grids, exchange-correlation functionals, density fitting | Not started |
| M17 | DFT gradients | Analytic DFT gradients, including the grid contributions, with geometry optimization and frequencies through the M4 machinery | Not started |
| M18 | Coupled-cluster methods beyond CCSD(T) | Correlated wave-function methods beyond CCSD(T) | Not started |
| M19 | EOM-CC | Equation-of-motion coupled cluster for excited and ionized states, after the ground-state methods | Not started |
| M20 | Periodic systems | Lattice sums, Brillouin-zone sampling | Not started |
| M21 | Relativistic methods | Two- and four-component Hamiltonians | Not started |

Owner decisions of 2026-12-10: ROHF was added to M3; Hartree-Fock gradients,
geometry optimization and frequencies follow Hartree-Fock as M4; configuration
interaction (M6) and reduced density matrices from CI wave functions (M7) come
before CCSD and CCSD(T) (M8), whose verification uses full CI; the MP2, CCSD and CCSD(T)
gradients follow as M9 and M10, and they also provide the reduced density matrices of
those methods; the PM6 corrections are PM6-DH2 and PM6-D3H4, PM7 follows them,
and the xTB methods are GFN2-xTB and g-xTB. Variational optimization of
reduced density matrices (semidefinite programming) is not in the roadmap.
EOM-CC follows the ground-state coupled-cluster methods as M19.
Gradients are kept apart from the energies of each method: the gradients of
the semi-empirical methods form M15, and the DFT gradients M17.

Hartree-Fock comes first because its self-consistent-field procedure can be
verified against analytic cases and invariants, and the semi-empirical methods
then reuse it.

## Exit criteria for every milestone

1. Permitted references are identified and their metadata verified in
   [`docs/references/bibliography.md`](docs/references/bibliography.md).
2. Derivations and normative formulations exist, with registered equation IDs.
3. Design documents exist for the modules involved.
4. The implementation follows the formulation and compiles for every supported
   scalar type.
5. Verification evidence is recorded under `docs/verification/`.
6. The regression cases of the milestone's directory under
   [`regressions/`](regressions/README.md) pass, together with those of every
   earlier milestone. The directory of milestone M*n* is `M` and *n* padded to
   six digits: `M000000` for M0, `M000012` for M12.
7. [`docs/provenance/derivation-map.md`](docs/provenance/derivation-map.md) is
   updated.

## Agreement with external programs for parametrized methods

For PM6, PM7 and xTB the publications may leave details undetermined, and the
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
