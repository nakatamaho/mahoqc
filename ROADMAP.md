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
| M10 | MP2 gradients | Analytic MP2 gradients (relaxed densities and the response equations they need), with geometry optimization and frequencies through the M5 machinery; MP2 reduced density matrices. RHF, UHF and ROHF references; for ROHF first the second-order energy itself | Done |
| M11 | CCSD and CCSD(T) gradients | Analytic CCSD and CCSD(T) gradients (Lambda equations, the triples contributions, and relaxed densities), with geometry optimization and frequencies through the M5 machinery; CCSD and CCSD(T) reduced density matrices | Done |
| M12 | Coupled-cluster methods beyond CCSD(T) | CC3, CCSDT, CCSDT(Q) and CCSDTQ energies; CCSDTQ is practical for small molecules only | Not started |
| M13 | EOM-CC | Equation-of-motion coupled cluster after the ground-state methods: excitation, ionization, electron attachment, spin flip, double ionization and double electron attachment with CCSD; EOM-CC3, EOM-CCSDT and EOM-CCSDTQ; left vectors, one-particle density and transition density matrices; analytic EOM-CCSD gradients with geometry optimization and frequencies through the M5 machinery | Not started |
| M14 | MNDO, AM1, PM3 and PM6 | Slater-orbital overlaps, NDDO integrals, core-core terms, energies | In progress |
| M15 | PM6 corrections | Dispersion and hydrogen-bond corrections to PM6: PM6-DH2 and PM6-D3H4 | Not started |
| M16 | PM7 | The PM7 method | Not started |
| M17 | xTB | Extended tight-binding methods GFN2-xTB and g-xTB, with their dispersion models | Not started |
| M18 | Semi-empirical gradients | Analytic gradients of PM6, PM6-DH2, PM6-D3H4, PM7, GFN2-xTB and g-xTB, with geometry optimization and frequencies through the M5 machinery | Not started |
| M19 | Density functional theory | Numerical grids, exchange-correlation functionals, density fitting | Not started |
| M20 | DFT gradients | Analytic DFT gradients, including the grid contributions, with geometry optimization and frequencies through the M5 machinery | Not started |
| M21 | Periodic systems | Lattice sums, Brillouin-zone sampling | Not started |
| M22 | Relativistic methods | Two- and four-component Hamiltonians | Not started |
| M23 | Larger basis sets and faster Hartree-Fock | Start from atomic densities; cc-pVTZ and larger correlation-consistent sets, also augmented; Fock matrix without a stored repulsion tensor, screening of integrals, parallel integrals. Made before M12 | In progress |

Owner decisions of 2026-12-10: ROHF was added to M3; Hartree-Fock gradients,
geometry optimization and frequencies follow Hartree-Fock; configuration
interaction and reduced density matrices from CI wave functions come before CCSD
and CCSD(T), whose verification uses full CI; the MP2, CCSD and CCSD(T) gradients
follow, and they also provide the reduced density matrices of those methods (the
milestone numbers of that decision shifted by one when point-group symmetry
became M4; the table above gives the current numbers); the PM6 corrections are PM6-DH2 and PM6-D3H4, PM7 follows them,
and the xTB methods are GFN2-xTB and g-xTB. Variational optimization of
reduced density matrices (semidefinite programming) is not in the roadmap.
EOM-CC follows the ground-state coupled-cluster methods as M19 (now M13).
Gradients are kept apart from the energies of each method: the gradients of
the semi-empirical methods form M15 (now M18), and the DFT gradients M17 (now M20).
The numbers M15, M17 and M19 here are those of that decision, before the
insertion of M4 and the move of 2026-12-27, both described next; the numbers in
parentheses are those of the table.

Owner decision of 2026-12-12: point-group symmetry was inserted as M4, before
the Hartree-Fock gradients; the milestones numbered M4 to M21 in the paragraph
above became M5 to M22.

Owner decision of 2026-12-27: the coupled-cluster methods beyond CCSD(T) and
EOM-CC follow the CCSD and CCSD(T) gradients directly. They were M19 and M20 and
are now M12 and M13; the milestones that were M12 to M18 are now M14 to M20. M12
contains CC3, CCSDT, CCSDT(Q) and CCSDTQ, each as a method for users.

Owner decision of 2027-01-01: the semi-empirical milestones M14 to M18 are
worked on ahead of M12 and M13, on the branch `semiempirical`. The numbers of
the milestones do not change. M14 to M18 need Hartree-Fock (M3) and, for the
gradients of M18, the paths of M5; nothing in them needs M12 or M13.
The same day the owner added MNDO, AM1 and PM3 to M14 as methods for users, next
to PM6. They share its integrals and its self-consistent field, and their
published results are a check of both before PM6.

Owner decision of 2027-01-01 on the parameters of M14: the published numbers of
MNDO, AM1, PM3 and PM6 are treated as data that may be redistributed, and are
committed under the rules for
[published parameter sets](SOURCE_INDEPENDENCE.md#published-parameter-sets):
numbers only, in a format of MahoQC, each file with its paper, table and DOI,
without layout, captions or text of the papers, and nothing from another
program. PM7 is decided in M16, after its supplement has been checked.

Owner decision of 2027-01-01: M23 is added and is made after M11 and **before M12**;
the numbers of the other milestones do not change. The repulsion tensor is stored
in full today, which for benzene in aug-cc-pVTZ would take about 235 GB. Order of the work:

1. a start from atomic densities, as an option, the default start stays; cc-pVTZ and aug-cc-pVDZ;
2. a Fock matrix from integrals that are not stored, screening with a derived bound, and parallel integrals. Screening is an option and off by default; with the documents of M23 this replaces the decision that [no integral is screened](docs/design/integrals.md);
3. aug-cc-pVTZ and larger sets, with the Hartree-Fock energy of benzene against published values.

The [owner decisions of 2027-01-02](docs/notes/scf/m23-larger-bases-notes.md#owner-decisions-2027-01-02)
settle direct energies only, a complete final phase after screening, basis sets
through aug-cc-pVQZ and partial comparison of basis parameters with the print.
The proposed parts are [below](#m23-parts).

Owner decision of 2026-12-27 on the scope of M13. It contains, as methods for users:

1. EOM-CCSD for excited states (EE);
2. for ionized (IP) and electron-attached (EA) states;
3. with spin flip (SF);
4. for doubly ionized (DIP) and doubly electron-attached (DEA) states;
5. EOM-CC3, with the CC3 ground state of M12;
6. EOM-CCSDT and EOM-CCSDTQ, practical for small molecules only;
7. left vectors, one-particle density matrices of the states and transition density matrices between them, with dipole moments and oscillator strengths;
8. analytic gradients of EOM-CCSD states, with geometry optimization and frequencies.

The gradients stay in M13, unlike those of the other methods, which have a milestone of their own.
Which of the kinds of states in 1 to 4 also get gradients, and for which kinds 5 and 6 are made, is decided
when the documents of M13 are written. The order of the parts is decided then too.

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
vectors and the limits of the tests in the programs of M3, M4, M6, M7 and M9; those of M5 and M8 use them. It is not a milestone and has no version of its own.
The source tree carries `m010-dev` from its first commit, as [closing a milestone](#closing-a-milestone)
prescribes; this does not start M10, which begins after the step.

1. Sources, notes, derivation, formulation, design and verification plan. Done on 2026-12-26.
2. The code of all modules concerned, with tests, manual pages and records. Done on 2026-12-26 ([results](docs/verification/scf.md#metric-results)).
3. Regression cases with references from the committed programs. Done on 2026-12-26 ([record](docs/verification/scf.md#metric-cases)).
4. The complete suites in every configuration, [butadiyne](docs/verification/scf.md#metric-butadiyne) once in Release and once with sanitizers outside the suite, and the manual read again: run on 2026-12-26 ([closure run](docs/verification/scf.md#metric-closure)). Accepted by the owner on 2026-12-27, with an exception for its tests above the target time for that run only.

The [plan and the acceptance list](docs/verification/scf.md#metric-step) are in the verification record.

<a id="m10-parts"></a>
**M10**, started on 2026-12-27 with the documents and the symbolic program of part A0. The owner decisions of 2026-12-26 are in the
[M10 notes](docs/notes/mp2/m10-mp2-gradients-notes.md#scope). Parts A0 to E are implemented, reviewed and judged by AI agents. Of part F the cases and samples, the second reading of the sources, the reading of the manual and the [whole suites](docs/verification/mp2-gradients.md#closure-run) are done. The [CI with both long jobs](docs/verification/mp2-gradients.md#closure-ci) passed, and the owner [accepted](docs/verification/mp2-gradients.md#owner-acceptance) M10 on 2026-12-30; the [exit criteria](docs/verification/mp2-gradients.md#exit-criteria) are listed with their limits.
Each part brings its own documents before its code, and is reviewed, judged and accepted alone.

| Part | Content | Needs |
| --- | --- | --- |
| A0 | Second-order energy of an ROHF determinant: [documents](docs/design/mp2.md#rohf-branch) and [symbolic program](docs/verification/mp2.md#rohf-symbolic) (proposed on 2026-12-26, reviewed and judged); step 1, the open-shell reference moves from `cc` to `posthf` without a change of any output ([implemented](docs/verification/mp2.md#rohf-step-1-results) on 2026-12-27, reviewed and judged); step 2, `rohf` in `mahoqc-mp2` with manual, schema, regression inputs and provenance ([implemented](docs/verification/mp2.md#rohf-step-2-results) on 2026-12-27, reviewed and judged; one budget is missed for three systems, for which the owner accepted a [second gate](docs/verification/mp2.md#rohf-step-2-second-gate) the same day) | M9, metric step |
| A | [Documents](docs/design/mp2-gradients.md) of the [unrelaxed densities](docs/formulation/mp2/mp2-densities.md) for all three references with a [symbolic program](docs/verification/mp2-gradients.md#symbolic-a) (proposed on 2026-12-26, reviewed and judged); independent verifier with a fixture; common reference, amplitudes, densities ([implemented](docs/verification/mp2-gradients.md#part-a-results) on 2026-12-27 as library code, reviewed and judged by AI agents; accepted by the owner on 2026-12-30) | A0 |
| B | [Documents](docs/design/mp2-gradients.md#response) with [symbolic programs](docs/verification/mp2-gradients.md#symbolic-b) (proposed on 2026-12-26, reviewed and judged); [linear solver](docs/formulation/linalg/minimum-residuals.md) for the [response equation](docs/formulation/gradients/orbital-response.md), frozen–active multipliers, relaxed and energy-weighted density for RHF and UHF. Step 1, the linear solver in `linalg` ([implemented](docs/verification/linalg.md#solver-results) on 2026-12-27, reviewed and judged by AI agents; one budget is missed by late steps of two test systems, exception accepted by the owner). Step 2, the [response](docs/design/mp2-gradients.md#response-interfaces) in the new module `response_gradient` ([implemented](docs/verification/mp2-gradients.md#part-b-results) on 2026-12-27 as library code; every budget is met; reviewed twice and [corrected](docs/verification/mp2-gradients.md#part-b-review) after judgements by AI agents; solver settings, one refused case in binary32 and no stability test in M10 are [owner decisions](docs/design/mp2-gradients.md#response-settings) of 2026-12-27; accepted by the owner on 2026-12-30) | Interface of A |
| B2 | [Documents](docs/design/mp2-gradients.md#rohf-response) with a [symbolic program](docs/verification/mp2-gradients.md#symbolic-b2) (proposed on 2026-12-27, reviewed and judged); the same for ROHF: one [response equation](docs/formulation/gradients/rohf-response.md) in the common orbitals. The [independent verifier](docs/verification/mp2-gradients.md#oracle-b2) with its fixture exists since 2026-12-27, reviewed and judged by AI agents. The code, in `response_gradient`, is [implemented](docs/verification/mp2-gradients.md#part-b2-results) since 2026-12-28 as library code; every budget is met and the solver settings of part B stay; reviewed and judged by AI agents, accepted by the owner on 2026-12-30 | A0, B |
| C | [Documents](docs/design/mp2-gradients.md#contraction) with a [symbolic program](docs/verification/mp2-gradients.md#symbolic-c) (proposed on 2026-12-27, reviewed and judged); [contraction](docs/formulation/gradients/correlated-gradients.md) of one- and two-particle densities with the derivative integrals; gradients of RHF and UHF, then ROHF. The [independent verifier](docs/verification/mp2-gradients.md#oracle-c) with its fixture exists since 2026-12-28, reviewed and judged by AI agents. Step 1, the code for all three references with the comparisons on this fixture and one energy difference for each reference, is [implemented](docs/verification/mp2-gradients.md#part-c-results) since 2026-12-28 as library code, reviewed and judged by AI agents, accepted by the owner on 2026-12-30. Step 2, the [evidence and the calibrations](docs/verification/mp2-gradients.md#part-c-step-2), exists since 2026-12-28, reviewed and judged by AI agents: the complete energy differences in the states of the plan, separated systems and singular responses, every comparison met. The constants of the noise are 2 and 5 (owner decision, 2026-12-28). The [difference](docs/verification/mp2-gradients.md#part-d-step-3-nine) of up to 6e-8 hartree from the energies of the preparation is one of the basis data given to the other program, and the black-box comparison, step 3 of part D, is [met](docs/verification/mp2-gradients.md#part-d-step-3), both since 2026-12-29. The owner [accepted the gradients](docs/verification/mp2-gradients.md#part-d-acceptance) of RHF, UHF and ROHF on 2026-12-29 | A, B; for ROHF B2 |
| D | [Documents](docs/design/mp2-gradients.md#density-matrices) with a [symbolic program](docs/verification/mp2-gradients.md#symbolic-d) (proposed on 2026-12-27, reviewed and judged); [MP2 density matrices](docs/formulation/mp2/mp2-density-matrices.md) of orders 1 and 2 as derivatives of the energy; new executable [`mahoqc-mp2-gradient`](docs/design/mp2-gradients.md#mp2-gradient-program) with its manual page. The [independent verifier](docs/verification/mp2-gradients.md#oracle-d) of the matrices with its fixture exists since 2026-12-28, reviewed and judged by AI agents. Step 1, the matrices of both orders with their checks as library code, is [implemented](docs/verification/mp2-gradients.md#part-d-results) since 2026-12-29: every budget is met, and the matrices are the derivatives of the energy with respect to a one- and a two-electron operator. It was [reviewed and judged](docs/verification/mp2-gradients.md#part-d-review) by AI agents. Step 2, the program with its keys, output, files, replay and [manual page](docs/manual/mahoqc-mp2-gradient.md), is [implemented](docs/verification/mp2-gradients.md#part-d-step-2) since 2026-12-29, [reviewed and judged](docs/verification/mp2-gradients.md#part-d-step-2-review) by AI agents. The review found a loss of digits in the weights of part C for [nearly dependent bases](docs/verification/mp2-gradients.md#part-d-near-dependence), which is corrected. Owner decision, 2026-12-29: the [gate of the covariance](docs/verification/mp2-gradients.md#part-d-covariance) of the total contains five times the residual of the response, so that this gate does not refuse NO2 any more with the default threshold, and [no warning](docs/verification/mp2-gradients.md#part-d-diagnosis) is given for lost digits with symmetry off. Step 3, the [comparison with PySCF](docs/verification/mp2-gradients.md#part-d-step-3) for all three references, was made on 2026-12-29: every component is within the limits of the plan. It was [reviewed and judged](docs/verification/mp2-gradients.md#part-d-step-3-review) by AI agents. The owner [accepted](docs/verification/mp2-gradients.md#part-d-acceptance) the gradients and one [setting](docs/verification/mp2-gradients.md#part-d-step-3-choice) that the plan does not contain on 2026-12-29, and the density matrices on 2026-12-30 | C |
| E | [Documents](docs/design/mp2-gradients.md#paths) with a [symbolic program](docs/verification/mp2-gradients.md#symbolic-e) (proposed on 2026-12-27, reviewed and judged); `method.correlation: "mp2"` in `mahoqc-optimize` and `mahoqc-frequencies`: evaluator with a method, [corrected energies, exchange of frozen orbitals and noise](docs/formulation/gradients/correlated-paths.md), manual pages. The [independent verifier](docs/verification/mp2-gradients.md#oracle-e) of the carried orbital sets with its fixture exists since 2026-12-29, reviewed and judged by AI agents, accepted by the owner on 2026-12-30; step 1, the evaluator with a method and the common function, is [library code](docs/verification/mp2-gradients.md#part-e-results) since the same day, and so is step 2, [keys, output, errors, harness and manual pages](docs/verification/mp2-gradients.md#part-e-step-2) of both programs, reviewed and judged by AI agents, accepted by the owner on 2026-12-30. Step 3, the [comparisons and calibrations](docs/verification/mp2-gradients.md#part-e-step-3), was made the same day, reviewed and judged by AI agents, accepted by the owner on 2026-12-30: results agree with energies of 512 bits and with another program within the limits, but the numbers of that program [change too much on tightening](docs/verification/mp2-gradients.md#part-e-step-3-external), an exception that the owner [accepted](docs/verification/mp2-gradients.md#part-e-step-3-decisions) on 2026-12-30 | D |
| F | Step 1, [regression cases, samples and fewer tests](docs/verification/mp2-gradients.md#part-f-step-1) with total energies of PySCF, was made, reviewed and judged by AI agents on 2026-12-30, accepted by the owner on 2026-12-30. On 2026-12-30 also step 2, the [second reading of the sources](docs/verification/mp2-gradients.md#source-fidelity) and the [reading of the manual](docs/verification/mp2-gradients.md#closure-manual) with corrections, and step 3, the [whole suites](docs/verification/mp2-gradients.md#closure-run) with the [exit criteria](docs/verification/mp2-gradients.md#exit-criteria). The [CI with both long jobs](docs/verification/mp2-gradients.md#closure-ci) passed; [acceptance](docs/verification/mp2-gradients.md#owner-acceptance) on 2026-12-30 | All |

*Open point between parts C and E* (owner decision, 2026-12-28). With 512 bits an SCF that started from almost converged orbitals took more steps than one from the default start: 121 to 123 against 71 and 73 for water and NH2, and OH did not converge in 200, against 24 or 25 ([record](docs/verification/mp2-gradients.md#part-c-differences)). **Closed on 2026-12-28.** Cause, as far as the runs show it: such a start excites more orbital rotations than eight stored DIIS pairs can remove together, and the iteration then converged only linearly. Remedy: up to 30 pairs in types with more than 53 bits (owner decision of the same day), but only while the residual is below the default threshold of binary64; binary32 and binary64 keep eight and every bit. OH, displaced by up to 0.009 bohr, takes 33 steps now ([record](docs/verification/scf.md#diis-history)).

<a id="m11-parts"></a>
**M11**, started on 2026-12-30 with the documents and the symbolic programs of part A. The owner decisions of that day are in the
[M11 notes](docs/notes/cc/m11-cc-gradients-notes.md#scope): forces for RHF, UHF and ROHF with and without a frozen core, with the closed-shell equations and spin blocks; full density blocks of the triples; one published open-shell molecule as an outside check.
All parts are implemented, reviewed and judged by AI agents, and accepted. The [CI with all long jobs](docs/verification/cc-gradients.md#closure-ci) passed, and the owner [accepted](docs/verification/cc-gradients.md#owner-acceptance) M11 on 2027-01-01; the [exit criteria](docs/verification/cc-gradients.md#exit-criteria) are listed with their limits.
Each part is reviewed, judged and accepted alone and has its own record. B and C can be made side by side, because the hand-over between them is fixed in the [conventions](docs/formulation/cc/cc-gradient-conventions.md).

| Part | Content | Needs |
| --- | --- | --- |
| A | [Conventions](docs/formulation/cc/cc-gradient-conventions.md), [multipliers and densities of CCSD](docs/formulation/cc/ccsd-multipliers.md), [triples](docs/formulation/cc/triples-gradient.md), [response with an occupied–virtual block](docs/formulation/gradients/orbital-response.md#occupied-virtual-block), [gradient and density matrices](docs/formulation/gradients/coupled-cluster-gradients.md), each with a derivation and exact symbolic programs; [design](docs/design/cc-gradients.md) with all interfaces and the [memory plan](docs/design/cc-gradients.md#memory); [verification plan](docs/verification/cc-gradients.md); [independent verifier](docs/verification/cc-gradients.md#oracle) with a fixture. [Reviewed and judged](docs/verification/cc-gradients.md#review-a) and [accepted by the owner](docs/verification/cc-gradients.md#owner-acceptance-a) on 2026-12-30 | M9, M10 |
| B | Multipliers and CCSD densities in spin blocks and closed-shell form: the contraction with a free AO row, a solver that takes a source, $D^{(0)}$, $\Theta$ and the blocks of $\Gamma_{\mathrm c}$. Implemented on 2026-12-30 ([results](docs/verification/cc-gradients.md#part-b-results)), [reviewed and judged](docs/verification/cc-gradients.md#review-b) the same day by AI agents, accepted by the owner on 2026-12-30 | A |
| C | Triples: energy, sources, density and weights in two passes, both forms. Implemented on 2026-12-30 as library code ([results](docs/verification/cc-gradients.md#part-c-results)), [reviewed and judged](docs/verification/cc-gradients.md#review-c) the same day by AI agents, and [joined with part B](docs/verification/cc-gradients.md#part-bc-results); accepted by the owner on 2026-12-30 | A; for $\Theta$ the contraction of B |
| D | Gradient library for both models: full reference, response, contraction with derivative integrals, corrected energy, noise constants; energy differences with many digits. Implemented on 2026-12-30: the library ([results](docs/verification/cc-gradients.md#part-d-results)), [reviewed and judged](docs/verification/cc-gradients.md#review-d) by AI agents, and its [measurements](docs/verification/cc-gradients.md#part-d-measured); accepted by the owner on 2026-12-30, with the noise constants $c_t=c_\lambda=1$ per bohr and the factor 1 of the two passes | B, C |
| E | [`mahoqc-cc-gradient`](docs/manual/mahoqc-cc-gradient.md) with the density matrices of orders one and two, manual page. Implemented on 2026-12-30 ([results](docs/verification/cc-gradients.md#part-e-results)), [reviewed and judged](docs/verification/cc-gradients.md#review-e) by AI agents and accepted by the owner on 2026-12-31 | D |
| F | [Optimization](docs/manual/mahoqc-optimize.md#optimization-with-cc) and [frequencies](docs/manual/mahoqc-frequencies.md#frequencies-with-cc), regression cases, samples: implemented on 2026-12-31 ([results](docs/verification/cc-gradients.md#part-f-results)), [reviewed and judged](docs/verification/cc-gradients.md#review-f) on 2027-01-01 by AI agents, accepted by the owner on 2027-01-01. [Published values](docs/verification/cc-gradients.md#part-f-published) of HO2 and F2 compared on 2026-12-31: 17 of 19 numbers within the limits, the two misses accepted by the owner on 2027-01-01. [Second reading of the sources](docs/verification/cc-gradients.md#source-fidelity) made on 2026-12-31, [reading of the manual](docs/verification/cc-gradients.md#manual-limits) on 2027-01-01. [Closure run](docs/verification/cc-gradients.md#closure-run) of 2027-01-01 with the [exit criteria](docs/verification/cc-gradients.md#exit-criteria); the [CI with all long jobs](docs/verification/cc-gradients.md#closure-ci) passed; [acceptance](docs/verification/cc-gradients.md#owner-acceptance) on 2027-01-01 | E |

<a id="m14-parts"></a>
**M14**, parts decided by the owner on 2027-01-01, who accepted part A on that day after review and judgement by AI agents. A holdout of the [list of cases](docs/verification/nddo-cases.tsv) that is missed keeps its part open until the cause is found or the owner accepts it. The owner decisions of that day are in the
[M14 notes](docs/notes/nddo/m14-pm6-notes.md#scope): total energy for every supported element, heat of formation only with verified atomic values, elements without d orbitals first, the MOPAC binary as a black box at the end.
Each part is reviewed, judged and accepted alone.

| Part | Content | Needs |
| --- | --- | --- |
| A | Documents for elements without d orbitals: [notes](docs/notes/nddo/m14-pm6-notes.md) with the [open points](docs/notes/nddo/m14-pm6-notes.md#open), formulation of the [overlap](docs/formulation/nddo/slater-overlap.md), the [two-center integrals](docs/formulation/nddo/two-center-integrals.md), the [Fock matrices](docs/formulation/nddo/nddo.md), [MNDO, AM1 and PM3](docs/formulation/nddo/mndo-am1-pm3.md) and [PM6](docs/formulation/nddo/pm6.md) with derivations and [exact programs](docs/verification/nddo.md#symbolic), [design](docs/design/nddo.md), [verification plan](docs/verification/nddo.md). Transcription of the parameter tables by independent runs | M3 |
| B | **MNDO, AM1, PM3.** Parameter sets as data with provenance record and check; reference program in Python for whole molecules; Slater functions, overlap, two-center integrals, Hamiltonian and core terms in C++; the two-electron part as a function in `scf` without a change of any output; RHF and UHF energies as library code. All printed elements; the integrals of MNDO and AM1 are at hand. Passed when the required cases of M1 to M8 in the [list of printed values](docs/verification/nddo.md#cases), frozen before this part, are met and its holdouts are calculated and every miss is settled; diagnostics do not count | A |
| C | **PM6 without d orbitals.** All 31 elements. Parameter set, core terms with the [rules inferred](docs/notes/nddo/m14-pm6-notes.md#result) from printed heats in part A, heat of formation with the nitrogen term and without molecules that are [open](docs/notes/nddo/m14-pm6-notes.md#alkynes), required cases and holdouts of T0 to T7 in the same [list](docs/verification/nddo.md#cases), frozen for PM6 before this part | B, owner decisions |
| D | **PM6 with d orbitals, 70 elements.** First the documents, reviewed alone: one-center integrals, point charges, overlap, rotation, free atoms, the remaining special core terms, exact programs. Then the code and the parameters of all elements with printed tests | C |
| E, first step | **Program for MNDO, AM1 and PM3.** [`mahoqc-nddo`](docs/manual/mahoqc-nddo.md) with schema, errors, restart, [regressions](regressions/M000014/README.md) and [samples](samples/M000014/README.md). The owner authorized this step before PM6 on 2027-01-01. Symmetry detection for Slater shells was not examined and remains open | B |
| E, remaining | **PM6 program and closure.** Extend `mahoqc-nddo` to PM6; examine symmetry; finish regression cases and samples; compare with the MOPAC binary, second reading of the sources, whole suites | D |

MNDO, AM1 and PM3 come first because their published heats of formation check the integrals and the self-consistent field before PM6, which shares both. By the owner decision of 2027-01-01 their program may come before PM6 is complete: the part of E that concerns them can follow B directly.

<a id="m23-parts"></a>
**M23**, started on 2027-01-01. Four parts are **proposed**; each is reviewed,
judged and accepted alone. [Verification and exit checks](docs/verification/larger-bases.md)
are proposed on 2027-01-02. The documents of parts 1 and 2 were [reviewed and judged](docs/verification/larger-bases.md#review-documents)
on the same day by AI agents; acceptance by the owner open. No implementation yet.

| Part | Content | Needs |
| --- | --- | --- |
| 1 | [Atomic density start](docs/formulation/scf/atomic-densities.md), off by default, and cc-pVTZ and aug-cc-pVDZ. [Design](docs/design/larger-bases.md#part-1-atomic-densities-and-the-start), [symbolic record](docs/verification/larger-bases.md#symbolic-record) and [plan](docs/verification/larger-bases.md#part-1) proposed, acceptance open | M2, M3, M4 |
| 2 | [Bit-preserving quartet evaluation](docs/formulation/integrals/molecular-integrals.md#pair-data), workers and [direct SCF](docs/formulation/scf/hartree-fock.md#unique-quartets), without screening. [Design](docs/design/larger-bases.md#part-2-direct-and-stored-integrals) and [plan](docs/verification/larger-bases.md#part-2-one-evaluator-workers-direct-scf) proposed, acceptance open | 1 |
| 3 | Optional screening with estimates and a complete final phase. Formulation and detailed plan to follow | 2 |
| 4 | aug-cc-pVTZ and aug-cc-pVQZ, published diatomic energies, required benzene aug-cc-pVTZ comparison and one aug-cc-pVQZ calculation | 1, 2; after 3 in the milestone order, not dependent on screening |

<a id="exit-criteria"></a>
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
