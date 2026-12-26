# Roadmap

This file is the authority on milestone order. A milestone is started only when
the previous one meets its exit criteria, and work stays inside the scope of the
current milestone ([`AGENTS.md`](AGENTS.md), "Milestones and scope").

| ID | Milestone | Scope | Status |
| --- | --- | --- | --- |
| M0 | Foundations | Notation, units and constants, scalar types, linear-algebra layer, input and output schema, regression harness | Done |
| M1 | System definition | Elements, geometry, charge and multiplicity, nuclear repulsion | Done |
| M2 | Gaussian basis and integrals | Basis functions, Boys function, overlap, kinetic, nuclear attraction, electron repulsion | Done |
| M3 | Hartree-Fock | Self-consistent field and convergence acceleration: restricted (RHF) first, then unrestricted (UHF) and restricted open-shell (ROHF) | Done |
| M4 | Point-group symmetry | Detection of the molecular point group (all point groups, including the linear and cubic groups) and symmetrization of the geometry; symmetry-adapted AO basis for all point groups, including degenerate irreducible representations; Hartree-Fock (RHF, UHF, ROHF) in the symmetry-adapted basis with irreducible-representation labels of the orbitals and occupations per irreducible representation | Done |
| M5 | Hartree-Fock gradients, geometry optimization, frequencies | Derivative integrals, analytic Hartree-Fock gradients (RHF, UHF, ROHF), geometry optimization, harmonic frequencies from finite differences of analytic gradients | Done |
| M6 | MP2 | Integral transformation and second-order perturbation energy | Done |
| M7 | Configuration interaction | Determinant-based CI: CIS (excited states), CISD, CASCI, and full CI | Done |
| M8 | Reduced density matrices | 1- to 4-particle reduced density matrices from CI wave functions, with checks of contraction, symmetry, N-representability conditions, and the energy recomputed from them | Done |
| M9 | CCSD and CCSD(T) | Coupled-cluster singles and doubles on a Hartree-Fock reference, verified against full CI, and the perturbative triples correction (T) | Done |
| M10 | MP2 gradients | Analytic MP2 gradients (relaxed densities and the response equations they need), with geometry optimization and frequencies through the M5 machinery; MP2 reduced density matrices | Not started |
| M11 | CCSD and CCSD(T) gradients | Analytic CCSD and CCSD(T) gradients (Lambda equations, the triples contributions, and relaxed densities), with geometry optimization and frequencies through the M5 machinery; CCSD and CCSD(T) reduced density matrices | Not started |
| M12 | PM6 | Slater-orbital overlaps, NDDO integrals, core-core terms, energies | Not started |
| M13 | PM6 corrections | Dispersion and hydrogen-bond corrections to PM6: PM6-DH2 and PM6-D3H4 | Not started |
| M14 | PM7 | The PM7 method | Not started |
| M15 | xTB | Extended tight-binding methods GFN2-xTB and g-xTB, with their dispersion models | Not started |
| M16 | Semi-empirical gradients | Analytic gradients of PM6, PM6-DH2, PM6-D3H4, PM7, GFN2-xTB and g-xTB, with geometry optimization and frequencies through the M5 machinery | Not started |
| M17 | Density functional theory | Numerical grids, exchange-correlation functionals, density fitting | Not started |
| M18 | DFT gradients | Analytic DFT gradients, including the grid contributions, with geometry optimization and frequencies through the M5 machinery | Not started |
| M19 | Coupled-cluster methods beyond CCSD(T) | Correlated wave-function methods beyond CCSD(T) | Not started |
| M20 | EOM-CC | Equation-of-motion coupled cluster for excited and ionized states, after the ground-state methods | Not started |
| M21 | Periodic systems | Lattice sums, Brillouin-zone sampling | Not started |
| M22 | Relativistic methods | Two- and four-component Hamiltonians | Not started |

Owner decisions of 2026-12-10: ROHF was added to M3; Hartree-Fock gradients,
geometry optimization and frequencies follow Hartree-Fock; configuration
interaction and reduced density matrices from CI wave functions come before CCSD
and CCSD(T), whose verification uses full CI; the MP2, CCSD and CCSD(T) gradients
follow, and they also provide the reduced density matrices of those methods (the
milestone numbers of that decision shifted by one when point-group symmetry
became M4; the table above gives the current numbers); the PM6 corrections are PM6-DH2 and PM6-D3H4, PM7 follows them,
and the xTB methods are GFN2-xTB and g-xTB. Variational optimization of
reduced density matrices (semidefinite programming) is not in the roadmap.
EOM-CC follows the ground-state coupled-cluster methods as M19 (now M20).
Gradients are kept apart from the energies of each method: the gradients of
the semi-empirical methods form M15 (now M16), and the DFT gradients M17 (now M18).
The numbers M15, M17 and M19 here are those of that decision, before the
insertion of M4 described next; the numbers in parentheses are those of the table.

Owner decision of 2026-12-12: point-group symmetry was inserted as M4, before
the Hartree-Fock gradients; the milestones numbered M4 to M21 in the paragraph
above are now M5 to M22.

Hartree-Fock comes first because its self-consistent-field procedure can be
verified against analytic cases and invariants, and the semi-empirical methods
then reuse it.

The owner accepted M5 on 2026-12-17. Its evidence, including the
[regression and external comparisons](docs/verification/gradients.md#part-e)
and the [AI second reading](docs/verification/gradients.md#source-fidelity)
of the sources, is in the verification record.

The owner accepted M6 on 2026-12-19. Its evidence, including the
[regression and external comparisons](docs/verification/mp2.md#part-e)
and the [AI second reading](docs/verification/mp2.md#source-fidelity)
of Møller and Plesset (1934), is in the verification record.

The owner accepted M7 on 2026-12-23. Its evidence, including the
[regression cases](docs/verification/ci.md#regression-cases), the
[external comparison](docs/verification/ci.md#external-ci), the
[closure run](docs/verification/ci.md#closure-run), the
[fix after it](docs/verification/ci.md#dense-backend-fix) and the
[AI second readings](docs/verification/ci.md#source-fidelity) of the sources,
is in the verification record. The owner decisions are in the
[M7 notes](docs/notes/ci/m7-ci-notes.md#scope).

The owner accepted M8 on 2026-12-24. Its evidence, including the
[regression cases and samples](docs/verification/rdm.md#record-part-f), the
[external comparison](docs/verification/rdm.md#external-rdm-results), the
[closure run](docs/verification/rdm.md#closure-run) and the
[AI second reading](docs/verification/rdm.md#source-fidelity) of the sources,
is in the verification record. The owner decisions are in the
[M8 notes](docs/notes/rdm/m8-rdm-notes.md#scope).

The owner accepted M9 on 2026-12-26. Its evidence, including the
[regression cases, samples and external comparison](docs/verification/cc.md#record-part-g),
the [closure run](docs/verification/cc.md#closure-run), the
[exit criteria](docs/verification/cc.md#exit-criteria) with what is limited, and the
[AI readings](docs/verification/cc.md#source-fidelity) of the sources, is in the
verification record. The first owner decisions are in the
[M9 notes](docs/notes/cc/m9-cc-notes.md#scope), the later ones in
[`HISTORY.md`](HISTORY.md).

<a id="metric-step"></a>
**Metric step between M9 and M10** (owner decisions of 2026-12-26). Molecules with nearly dependent bases
were [refused](docs/verification/cc.md#reference-metric) because of rounding. This step corrects the orthonormal
vectors and the limits of the tests in the programs of M3, M4, M6, M7 and M9. It is not a milestone and has no version of its own.
The source tree carries `m010-dev` from its first commit, as [closing a milestone](#closing-a-milestone)
prescribes; this does not start M10, which begins after the step.

1. Sources, notes, derivation, formulation, design and verification plan. Done on 2026-12-26.
2. The code of all modules concerned, with tests, manual pages and records. Done on 2026-12-26 ([results](docs/verification/scf.md#metric-results)).
3. Regression cases with references from the committed programs. Done on 2026-12-26 ([record](docs/verification/scf.md#metric-cases)).
4. The complete suites in every configuration, [butadiyne](docs/verification/scf.md#metric-cases) once in Release and once with sanitizers outside the suite, the manual read again, and acceptance by the owner.

The [plan and the acceptance list](docs/verification/scf.md#metric-step) are in the verification record.

<a id="gausslet-line"></a>
## Gausslet line

Owner decision, 2026-12-21: separate sequence on `gausslet` from M7 part B,
not a renumbering or dependency of the M milestones. The main line has host
priority. See [scope and open questions](docs/notes/gausslet/g0-gausslet-notes.md)
and [G0 gates](docs/verification/gausslet.md#parts).

| ID | Milestone | Scope | Status |
| --- | --- | --- | --- |
| G0 | Uniform gausslet | Documents first; regenerate ternary filters, refine and orthogonalize a one-dimensional Gaussian grid, verify properties | Done |
| G1 | Resolution and integrals | Coordinate map, identity overlap, kinetic, position and Gaussian factors, precision-controlled Gaussian sum for the Coulomb kernel | Done |
| G2 | Product basis | One then several centers, full one-body matrix, two-index integral diagonal interaction with measured error, nuclear repulsion from `system`, matrix export | In progress |
| G3 | Gausslet RHF | Identity metric, Coulomb and exchange from two-index interaction; compare He, H2, LiH and Be with Gaussian HF and published limits; neutral H as a one-electron and occupied-spin J−K control, not paired RHF (owner decision 2026-12-21) | Not started |
| G4 | Executable and interchange | Manual and export of one-body and interaction matrices, nuclear repulsion and orbitals for later coupled cluster after M9 | Not started |
| G5 | Optional extensions | Hybrid gausslet/Gaussian or nested basis | Not started |

G0 is library-only. By the
[owner decision of 2026-12-21](docs/notes/gausslet/g0-gausslet-notes.md#g-numbers)
its registered scientific checks take the place of exit criterion 6 below.
Criterion 8 does not apply, because G0 adds no executable, input key or output.
The amendments for the G numbers are due before their first use in a later G
milestone. The exit review of G0 is dated 2026-12-24.
The owner accepted G0 on 2026-12-24.
G1 started the same day with its [documents](docs/notes/gausslet/g1-mapped-integrals-notes.md)
and [plan of parts](docs/verification/gausslet-integrals.md#parts). It is library-only
too, and criteria 6 and 8 are treated as for G0 (owner decision of 2026-12-26).
The owner accepted G1 on 2026-12-26.
G2 started the same day with its [documents](docs/notes/gausslet/g2-product-basis-notes.md)
and [plan of parts](docs/verification/gausslet-product.md#parts), which the owner accepted.
It is library-only as well, and criteria 6 and 8 are treated as for G0 and G1.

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
8. The [user manual](docs/manual/README.md) covers every executable, input key,
   output member, default, warning and error added or changed by the
   milestone, with the details, links to the derivations and the cited sources
   required by [`AGENTS.md`](AGENTS.md#docsmanual), and every page of the
   manual records `Verified at M<n>` for this milestone after the whole manual
   has been re-read against the code.

<a id="closing-a-milestone"></a>
## Closing a milestone

The top-level [`CMakeLists.txt`](CMakeLists.txt) states the milestone of the
source tree in one line, `set(MAHOQC_MILESTONE mNNN-dev)`, from which the
[version text](docs/design/input-output-schema.md#version-text) of every
output is formed (owner decision of 2026-12-24).

1. After the owner has accepted the milestone, its closing commit removes
   `-dev` from that line and records the milestone as Done in the table above.
2. That commit is tagged with its version text, the UTC committer date and the
   milestone, for example `20261231-m008`. An amended or rebased commit can
   have another date, so the tag is made last, from the output of a clean
   build of the commit. Before tagging, `provenance.source_revision` must be
   exactly the full closing commit, without `-modified`, and
   `provenance.version` must be a date, not `unknown`, followed by the closed
   milestone: the UTC committer date of that commit and `-mNNN` without
   `-dev`. If either is unknown, modified or different, stop and do not tag.
   Pushing the tag needs the approval of the owner, like every push.
3. The first commit on the main line after the closing commit sets the line to
   the number of the next milestone with `-dev`; it need not be a separate
   commit. This only keeps the version text right: it does not start the
   scientific work of that milestone, whose start follows the rules of this
   document.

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
