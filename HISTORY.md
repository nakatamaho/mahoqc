# History

This file records when MahoQC and its milestones started and finished. The
order and scope of milestones are defined in [`ROADMAP.md`](ROADMAP.md). Times
are Japan Standard Time.

## Earlier repository (August 2026)

- Started on 2026-08-24 and last changed on 2026-08-25, in 22 commits.
- Policies: the source-independence policy, the development chain from notes
  to provenance, the equation-ID rules, and the normative notation.
- Code: first implementations of the geometry, Gaussian basis functions, the
  Boys function, and the molecular integrals, all with `double` only,
  row-major storage, and text output.

## Restart (2026-12-07)

- On 2026-12-07 at 11:45 the repository was restarted from a blank slate
  (commit `0e41fd5`). The new architecture rests on:
  - C++20, templated over the scalar type from binary32 to multiple
    precision;
  - BLAS and LAPACK called directly, with MPLAPACK for multiple precision;
  - column-major storage;
  - Hartree atomic units internally;
  - JSON input and output with binary side-car files.
- Carried over unchanged: [`SOURCE_INDEPENDENCE.md`](SOURCE_INDEPENDENCE.md),
  the development chain and equation-ID rules in [`AGENTS.md`](AGENTS.md), the
  normative notation in
  [`docs/formulation/notation.md`](docs/formulation/notation.md), the verified
  bibliography entries, the naming rules, and the checking tools.
- Derived and implemented again under the new architecture: the geometry,
  basis functions, the Boys function, and all integrals, together with their
  derivations, formulations, verification records, and symbolic verifiers.

## Gausslet line

G0 started 2026-12-21 on `gausslet` from `6daab4a` (M7 part B), with
[one-dimensional construction documents](docs/notes/gausslet/g0-gausslet-notes.md).
Owner decisions of 2026-12-21: [separate G milestones](ROADMAP.md#gausslet-line),
main line first on the shared host, no G0 changes to `core`, `linalg`, `io`,
`system` or `scf`, RHF only for the first HF milestone, test systems H, He,
H2, LiH and Be. Preserve orthonormal sites, two-index interaction and all
four real precisions for G4 export to Gausslet coupled cluster after M9.
Owner decisions of 2026-12-21 on the G0 document questions: an independently
regenerated, certified member is acceptable without matching a published root
or compactness; neutral H is a one-electron and occupied-spin self-interaction
check, not a paired RHF state; G000000, G000001, ... are reserved for
gausslet-line regressions and samples by prospective policy amendments; pilot
accuracy goal 1 mEh per resolved closed-shell system.
G0 part A (the ternary unitary circuit) committed in `62d0337`. G0 part B0
(bounded discovery v1 and independent isolation) in `15d4b03`: eight of the
nine classes certified; W1092 exhausted all 256 v1 starts at 256 and 512 bits with
identical dispositions, which is not a proof that no root exists. Owner
decisions of 2026-12-22: W1092 moves to an extended, unresolved class and part
B proceeds with the eight certified classes (a later v2 search is a separate
design item); the long discovery test is split into a passing exact
reproduction of the v1 exhaustion and a separate unresolved W1092 promotion
check; gausslet-line builds and tests run concurrently with the main line at
the lowest priority on at most two cores.
G0 part B (refinement and discrete exactness) in `2509f24`. From part C on,
implementation and review are by Pi with Claude Opus 5.6 and judgement by Pi
with GPT 6.3 astra (owner decision of 2026-12-22); the gausslet line may use
three cores (owner decision of 2026-12-23).
G0 part C (inverse square root, cascade and Gram checks) in `2fff4bd`. Owner
decision of 2026-12-23: the nine native Gram rows refused at width 5/4 with
one stage (W660 at every precision; W220, W440, W872 at orders 14 and 18, and
Type I six at 24 bits) stay documented capability limits under the existing
ceilings; no separate budget for wide primitives.
Owner decisions of 2026-12-23 for part D: per part only the part's own tests
and the tests of changed existing code run; the least-squares fit diagnostic is
accepted when its defect bound stays within half of the point-value ceiling
times the sum of the absolute delivered coefficients. That rule was adopted
after the fixed reconstruction ceiling had failed for ill-conditioned fits;
every excess over the fixed ceiling is still recorded.
Heavy gausslet tests are `long` tests in sanitizer builds and default tests in
the others (owner decision of 2026-12-23).
G0 part D (evaluator and approximation measurements) in `1523037`, record of
the closure runs in `fdf79eb`. Exit review of G0 on 2026-12-24. A
second independent check of that review led to argument checks in the part C
and D headers; values for valid input are unchanged. G0 accepted by the owner
on 2026-12-24 at commit `5acb924`.
G1 started 2026-12-24 with
[documents on the map, the integrals and the Coulomb sum](docs/notes/gausslet/g1-mapped-integrals-notes.md),
reviewed the same day. Owner decisions of 2026-12-24: W652 with one stage, unit
width and map strength 0.28 is the first candidate, not a default; settings stay
explicit until the G3 closed-shell tests; separate absolute error shares of 0.4,
0.4 and 0.2 mEh with frozen screens; large operators as one-dimensional factors,
dense matrices only on request; complete line data from the caller without MPFR,
a bundle with G4; high precision tested on small cases.
Documents in `b4f1b65`. `core` gained `asinh` for part A (owner decision of
2026-12-24, an exception to the rule of unchanged shared modules) in `833b95e`;
part A (coordinate map and sites) in `2e55675`. `core` gained `expm1` and `log1p`
for part B (owner decision of the same day, same exception) in `f2f5873`; part B
(Gaussian sum for the Coulomb kernel) in `e926aab`. Part C (mapped basis and
one-body integrals) in `208c30b`. Owner decisions of 2026-12-25 for part D (pair
factors), after a cost pilot: a sharper derived rounding estimate of the map
with the goal and all integer decisions unchanged; exchanged sums and no
interpolation table; the common retry and refusal stay; high precision tested
on He with five sites and four exponents; these documents in `e73dddc`. The
sharper estimate and part D (pair factors) were implemented on 2026-12-25, in a
second implementation because a first one was lost before it was committed, and
corrected after review on 2026-12-26, with the owner decisions of that day on the
review (halo without the pair factors, sanitizer tests kept, certificate refusal,
field convention deferred to G2, hidden peaks only for the chosen rule, goals of
849 bits refused). Part E (closure) on 2026-12-26: W432, W652 and W872 compared on
the G1 rows of the promotion table, where W872 fails the locality screen as
expected; no default chosen. Owner decision of the same day: the `long` grids of G0
run in Release only, now and in later milestones, without a separate limit for
sanitizers. Exit review of G1 on 2026-12-26: part E accepted with minor changes. The
[second reading](docs/verification/gausslet-integrals.md#second-reading) of the
sources followed, with corrected citations and no changed equation. Owner decisions of
the same day: exit criteria 6 and 8 are treated as for G0, the other `long` tests need no run
with sanitizers in G1, and CI runs through a pull request before the acceptance. This
[run](docs/verification/gausslet-integrals.md#ci-run) succeeded on the same day. G1 accepted
by the owner on 2026-12-26 at commit `5d5e702`.
G2 started on 2026-12-26 with
[documents on the product basis](docs/notes/gausslet/g2-product-basis-notes.md), reviewed
in four rounds and accepted by the owner the same day with
[nine decisions](docs/notes/gausslet/g2-product-basis-notes.md#owner-decisions): module
`gausslet_product` in layer 2, refusal of small weights, one rule for cross terms, shared
centers for close projections, energies for one and two nuclei only, the shifted inverse
of the kinetic energy in the library, unchanged test limits, exit criteria 6 and 8 as for
G0 and G1, and the rule for quoting small errors of the diagonal rule.
G2 part A (plan and one-body operator, module `gausslet_product`) was implemented on
2026-12-26 ([record](docs/verification/gausslet-product.md#part-a-record)). The same day the owner
decided that its three heaviest MPFR tests run in Release only.
G2 part B (two-index diagonal interaction) followed on 2026-12-27
([record](docs/verification/gausslet-product.md#part-b-record)), with owner decisions of the day
before on its tests: an internal entry for given sums, panels in binary64 arithmetic as oracle,
and no sanitizer runs for the complete sums and for MPFR beyond given factors.
G2 part C (error of the diagonal rule by complete integrals, test code only) followed the same day
([record](docs/verification/gausslet-product.md#part-c-record)): He, H2, Be and LiH pass the gate
of 0.4 mEh, the largest error is 0.0014 mEh. Five owner decisions of the day on its tests, among
them that the full-size runs are `long` and local only.
G2 part D (content of the export, rebuild, promotion rows) was implemented on 2026-12-27 in `13c9d46`
([record](docs/verification/gausslet-product.md#part-d-record)): W652 meets every row of G2, W432 fails
three of five; no default chosen. Five owner decisions of the day, among them that checksums and versions
belong to G4. Exit review of G2 on 2026-12-27: no scientific fault, corrections of documents only. The
[whole suites](docs/verification/gausslet-product.md#whole-suites) passed in all four builds, some tests
only when repeated after a time limit under load, and the [CI](docs/verification/gausslet-product.md#ci)
passed with its long checks. G2 accepted by the owner on 2026-12-28 at commit `81a71a3`.
G3 started on 2026-12-28 with
[documents on closed-shell Hartree–Fock](docs/notes/gausslet/g3-gausslet-rhf-notes.md), reviewed in
four rounds and accepted by the owner the same day with
[nine decisions](docs/notes/gausslet/g3-gausslet-rhf-notes.md#owner-decisions): module `gausslet_scf`
in layer 3, a growing trial space solved by `scf`, reference energies by two own programs with published
limits as a further check, margin and spacing added to the basis share, no default threshold and full
systems in binary64 only, stability and relaxation in test code, one joint row for finer integrals as a
departure from the rule of one change at a time, exit criteria 6 and 8 as before, and the relaxation as
an estimate.
G3 [part A](docs/verification/gausslet-rhf.md#part-a-record) (Fock action and energy of a determinant) followed on 2026-12-28 in `9e3aba0`,
[part B](docs/verification/gausslet-rhf.md#part-b-record) (solver) in `30dba29` with a later rule for a rising energy in `5a55c2e`,
[part C](docs/verification/gausslet-rhf.md#part-c-record) (reference energies by two routes) in `951c1ab`,
[part D](docs/verification/gausslet-rhf.md#part-d-record) (error of the diagonal rule for self-consistent orbitals) in `70230c5` and
[part E](docs/verification/gausslet-rhf.md#part-e-record) (shares of the error) in `b0ac536`, both on 2026-12-29. With W652 and strength 0.28
all twelve shares of He, H2, Be and LiH are within the limits that G1 had fixed; no default was chosen.
Owner decision of 2026-12-29 on lighter [rules for the checks](docs/notes/gausslet/g3-gausslet-rhf-notes.md#decisions-qa).
The [closure](docs/verification/gausslet-rhf.md#closure): local long tests, exit review and CI with its long checks at `e66b70b`.
G3 accepted by the owner on 2026-12-30.
G4 (executable and export) started on 2026-12-29 with [documents](docs/notes/gausslet/g4-executable-notes.md)
and [nine decisions](docs/notes/gausslet/g4-executable-notes.md#owner-questions) of the same day.
[Part A](docs/verification/gausslet-executable.md#part-a-record) (line data, export and reader) in `bcbdd2c`,
[part B](docs/verification/gausslet-executable.md#part-b-record) (`mahoqc-gausslet-scf` and its manual page) in `0dc127e`,
[part C](docs/verification/gausslet-executable.md#part-c-record) (measurements) with the corrections of the
[exit review](docs/verification/gausslet-executable.md#exit-review) in `217e26a` and the regression cases of complete runs in `6a187a5`, all on 2026-12-30.
The CI with its long checks at `4b9153f`. G4 accepted by the owner on 2026-12-30.
Owner decision of 2026-12-30: G5 is MP2 and G6 is coupled cluster. G5 started that day with
[documents](docs/notes/gausslet/g5-gausslet-mp2-notes.md) and [nine decisions](docs/notes/gausslet/g5-gausslet-mp2-notes.md#owner-questions);
[part A](docs/verification/gausslet-mp2.md#part-a-record) (virtual space and the energy in it) followed the same day,
[part B](docs/verification/gausslet-mp2.md#part-b-record) (one step in the whole basis)
[part C](docs/verification/gausslet-mp2.md#part-c-record) (`mahoqc-gausslet-mp2` and its manual page)
and [part D](docs/verification/gausslet-mp2.md#part-d-record) (reference programs and measurements): with the stated settings the shares of the
error of the second-order energy are met for He, H2, Be and LiH, for these four only. Commits `ecc6651`, `f254e14`, `5539c24` and `853e237`,
regression cases `2c32883`, CI with its long checks at `c4bbfa4`. G5 [accepted](docs/verification/gausslet-mp2.md#exit-criteria) by the owner on 2026-12-30.
G6 (coupled cluster) started the same day with [documents](docs/notes/gausslet/g6-gausslet-cc-notes.md)
and [eight decisions](docs/notes/gausslet/g6-gausslet-cc-notes.md#owner-questions).
[Part A](docs/verification/gausslet-cc.md#part-a-record) (CCSD of an active space and the residual in the whole basis) in `5223e2c`,
[part B](docs/verification/gausslet-cc.md#part-b-record) (`mahoqc-gausslet-cc` and its manual page) in `a3ee4ec`,
[part C](docs/verification/gausslet-cc.md#part-c-record) (reference programs and measurements) in `9a0386c`, all on 2026-12-31: with the stated settings the shares of
the error are met for He and H2 against own values of the exact energy; for Be and LiH those of the virtual space and the diagonal rule are met,
and the distance from the basis limit is estimated. This holds for these four only. [Exit review](docs/verification/gausslet-cc.md#exit-review) the same day. CI with its long checks at `9a0386c`.
G6 [accepted](docs/verification/gausslet-cc.md#exit-criteria) by the owner on 2026-12-31.

## Milestones

| ID | Milestone | Started | Finished | Notes |
| --- | --- | --- | --- | --- |
| M0 | Foundations | 2026-12-07 | 2026-12-08 | Design decisions from 2026-12-07; modules `core`, `linalg`, `io`; regression harness; CI for every scalar type. Accepted together with M1. |
| M1 | System definition | 2026-12-08 | 2026-12-08 | Documents committed in `881afa2`; `system` and `mahoqc-system` in `27e5616`; regression cases in `41c2a4f`. Accepted by the owner in `bbb6522`. |
| M2 | Gaussian basis and integrals | 2026-12-09 | 2026-12-11 | Documents committed in `37e91ed`; `basis` and the Boys function in `cb5b798` (part A); integral oracles in `f6a7efd`; integrals and `mahoqc-integrals` in `b47bde0` (part B); basis-set data read at run time in `bf4e6e9` and `d0177da`, regression cases in `331ce4f` (part C); black-box comparison with PySCF in `b13d248`; acceptance review fixed in `63b8195`. Accepted by the owner on 2026-12-11. |
| M3 | Hartree-Fock | 2026-12-11 | 2026-12-11 | Owner decisions of 2026-12-11 (ROHF by Roothaan (1960), aufbau occupations, defaults and tolerances approved). Documents in `b571bce`; RHF and DIIS in `a31f778` (part A); UHF in `13e7596` (part B); ROHF in `ee8e64e` (part C); regression cases, samples, and black-box comparison with PySCF in `2117e2f` (part D); acceptance review fixed in `04d71d5`. Accepted by the owner on 2026-12-11. |
| M4 | Point-group symmetry | 2026-12-12 | 2026-12-13 | Inserted before the Hartree-Fock gradients by owner decision of 2026-12-12. Documents in `34b9ae9`; detection and symmetrization in `c39b6af` (part A); computed species and symmetry-adapted AOs in `e59101d` (part B); symmetry-blocked SCF and schema migration in `7a2bb09` (part C); regression cases, samples, and black-box comparison with PySCF in `b62de4b` (part D); detection defaults frozen in `6e6f478`. Accepted by the owner on 2026-12-13. |
| M5 | Hartree-Fock gradients, geometry optimization, frequencies | 2026-12-13 | 2026-12-17 | Owner decisions of 2026-12-11 (Q1–Q9): module `scf_gradient`; derivative integrals by angular-momentum raising and lowering; Hessian by finite differences of analytic gradients; Cartesian trust-region BFGS; masses of the most abundant isotope. Owner decisions of 2026-12-13 (D1–D8): derivative kernels public in `integrals`; method-independent modules `optimization` and `frequencies`, independent of each other, each with its own provider interface, rigid-motion vectors in `system`; truncated retained spaces supported; neutral-atom masses, AME2020 masses only, tie is an import error; no partial results on `not_converged`; constructed masses in regression cases; PySCF limits. Judge decisions of 2026-12-13 (J1, J2): the `frequencies` provider returns energy and gradient, both required; orthonormalization of the rigid-motion vectors in `system` by modified Gram–Schmidt on plain arrays, `system` staying free of `linalg`. Documents in `18543af`; derivative integrals and the nuclear repulsion gradient in `bb48440` (part A); the user manual for M0–M4 in `4e5bdf0`; Hartree-Fock gradients in `0b78ec5` (part B); geometry optimization in `ee44a57` (part C); frequencies in `05c01cf` and `de5cb5b` (part D); regression cases, samples, and black-box comparison with PySCF in `6cea5ab` (part E); source-fidelity second reading by an AI reader in `8980eeb`; whole-manual exit review in `ca2b505`. Accepted by the owner on 2026-12-17. |
| M6 | MP2 | 2026-12-17 | 2026-12-19 | Owner decisions of 2026-12-17: conventional RHF and UHF MP2, opt-in frozen core, separate unscaled same-spin and opposite-spin energies, M4 symmetry blocking in both transformation and energy. Owner decisions of 2026-12-17 (as recommended): one per-spin `mp2.frozen_core` count of whole levels, no frozen virtuals; a fresh SCF at least as tight as the M3 defaults with resolved positive gaps, otherwise refusal; executable `mahoqc-mp2`, `results.mp2`, `mp2.memory_mib` default 512 MiB, no disk. Documents in `bce6e42`; rectangular four-index transformation in `cc25629` (part A); symmetry-blocked slices and streaming in `01b1680` (part B); energies, numerical gates and calibration in `02b39a8` (part C); `mahoqc-mp2` in `7bcdd08` (part D); regression cases, samples, black-box comparison with PySCF, the AI second reading of Møller and Plesset (1934) and the whole-manual exit review in `8bb0fd9` (part E). Owner dispositions of 2026-12-19: documented build substitutions for the manual check; the two M6 long checks in place of a full long checkpoint. Accepted by the owner on 2026-12-19. |
| M7 | Configuration interaction | 2026-12-19 | 2026-12-23 | Owner decisions of 2026-12-19: determinant-based CIS (excited states), CISD, CASCI and full CI; RHF and ROHF reference orbitals only, CI on UHF orbitals out of scope; determinant space of a requested projection with the spin expectation of every root computed and only roots of the requested total spin reported, no configuration-state-function basis; blocking by the largest Abelian (D2h-type) subgroup of the M4 working group with full-group labels where determinable; frozen core as in MP2 (one integer count, default all electrons, whole levels) and CASCI inactive orbitals outside the active space; an integral-file (FCIDUMP) writer as a converter outside the modules, no reader. Owner decisions on the review of 2026-12-19: ROHF truncated spaces by class sectors, ROHF CIS being the sectors with excitation level at most one minus the reference multiplet and CISD level at most two, with their exact content stated and reported as larger than determinant ROHF-CIS (equal to ordinary CIS/CISD for RHF); full-group labels by the angular-momentum route (squared axial component for linear molecules, squared total orbital angular momentum for atoms, from the one-body rotation generators) with the unambiguous-restriction rule for other degenerate states; new module `ci` and executable `mahoqc-ci` confirmed, an FCIDUMP only from a CI run. Documents reviewed and judged on 2026-12-19. Determinant spaces, strings and spin in `db24276` (part A); the Hamiltonian in `6daab4a` (part B); eigensolvers in `6fa2e57` (part C); reference orbitals, frozen core, CASCI and symmetry in `61d2b2f` (part D); full-group labels in `3d21154` (part E); `mahoqc-ci` and `mahoqc-fcidump` in `a1a1459` (part F); regression cases, samples, black-box comparison with PySCF, AI second readings and the whole-manual exit review in `b35e94c` (part G); authorization of the published FCIDUMP format description as an interface specification in `c715801`; dense solves relative to a shift, after a binary32 residual failed in CI on another BLAS kernel, in `fe98ff6`. Owner dispositions of 2026-12-22: the documented build substitutions for the manual check; one-pass Release timing in place of the three-run speed calibration; the tests above the 30 s target in the closure run, under load from other work, as an exception. Accepted by the owner on 2026-12-23. |
| M8 | Reduced density matrices | 2026-12-23 | 2026-12-24 | Owner decisions of 2026-12-23: no orbital limit, only the memory limit, packed spin blocks, order 2 by default and orders 3 and 4 on request; all returned roots, transition matrices of order 1 only, averages over degenerate roots deferred; spin blocks stored, spin-summed orders 1 and 2 also reported; P, Q and G in the output, T1 and T2 optional and off by default; new module `rdm` and optional `ci.density` in `mahoqc-ci`, no new executable. Documents accepted by the owner on 2026-12-23, milestone accepted on 2026-12-24. |
| M9 | CCSD and CCSD(T) | 2026-12-24 | 2026-12-26 | Owner decisions of 2026-12-24: RHF, UHF and ROHF references, ROHF with spin-orbital amplitudes and no spin-adapted open-shell theory; frozen core as in MP2, for ROHF taken for each spin after the semicanonical step over the full spaces (decided later the same day, replacing a common core frozen first); a spin-orbital formulation in spin blocks and a separate closed-shell one, the latter the default for RHF; new module `cc` and executable `mahoqc-cc`; contractions requested through an interface, with only the AO backend in M9; memory limit only, no disk, no symmetry-blocked amplitudes; `--version` in every executable; original papers unavailable at first, supplied by the owner and compared later the same day, eight further papers after them; $\mathcal T_1$ diagnostic for RHF references only. Documents proposed, reviewed, judged, revised and rechecked on 2026-12-24 by AI agents; accepted by the owner on 2026-12-24. Owner decision of 2026-12-25: `cc.max_iterations` 300 by default for MPFR, 100 for the other types. Owner decisions of 2026-12-26: the default of `cc_residual` grows with the number of retained orbitals; the cache of ranks in the check of forbidden amplitudes is removed; ROHF without a comparison with an external program is accepted; the limit of the metric test with symmetry off is a separate step after M9. Documents in `9663c60`; neutral interfaces, module, contraction interface and verifier in `10922fe` (part A); spin blocks and solver in `4d8f12d` (part B); closed shell in `5a252a3` (part C); ROHF, frozen core and symmetry check in `81fa351`, with a test corrected in `688a3be` (part D); triples in `d7d666b` (part E); `mahoqc-cc` and `--version` in `2304e03` (part F); regression cases, samples and black-box comparison with PySCF in `1d56cd8` (part G); rank cache in `fb79bca`; default of `cc_residual` in `1a88191`, with a binary32 reference in `8e8f55d`. Milestone accepted by the owner on 2026-12-26. |
| M10 | MP2 gradients | 2026-12-27 | 2026-12-30 | Owner decisions of 2026-12-26: RHF, UHF and ROHF references; for ROHF first the second-order energy, ROHF-MBPT(2) in semicanonical orbitals with singles and the frozen core of M9; density matrices as energy derivatives; new `mahoqc-mp2-gradient`, and MP2 in `mahoqc-optimize` and `mahoqc-frequencies`; all decisions in the [notes](docs/notes/mp2/m10-mp2-gradients-notes.md#scope). Two disclosures with the owner decisions on them: a [page](docs/provenance/derivation-map.md#m10-page-disclosure) and [source lines in an error message](docs/provenance/derivation-map.md#m10-traceback-disclosure) of another program. Owner decisions of 2026-12-27: a second gate for the energies of three ROHF systems; the published energy of Li3 as a long check; products lost to underflow count as zero in MP2 and CI; `mahoqc-cc` refuses a scale of its reduction limit that is NaN; an exception for late steps of the linear solver in two test systems; settings of the response with at most 200 steps, one refused case in binary32 stays an error, no test of stability. Of 2026-12-28: constants 2 and 5 of the noise; up to 30 DIIS pairs in types with more than 53 bits, whose gate was accepted on 2026-12-29. Of 2026-12-29: the gradients of RHF, UHF and ROHF are accepted, with one setting of their comparison; the gate of the covariance contains the residual of the response; no warning for lost digits; Clang is no longer tested. Of 2026-12-30: a missed condition on tightening in the comparison of part E is an exception for that comparison alone; the constants 2 and 5 stay; the additional rows for OH and eight long tests are accepted; 46 selected checks weekly and at closures, six measurements by hand. [Links to the records](docs/verification/mp2-gradients.md#owner-acceptance). Documents in `9633fe8` to `7fd0632`; ROHF energy in `b3bfd98`, `1d95260`, `ccccaac`, `806a7dc` (part A0); densities in `54d8e86`, `857cf22` (A); solver and response in `6c79ff2`, `73d5fce`, `908cc96` (B); ROHF response in `dc11c2c`, `1e37484` (B2); gradient in `a55063d`, `0e7a508`, `197abb5` (C); DIIS history in `81b29e6`; density matrices, program and comparison in `ae51600`, `c501f52`, `df3e821`, `7b71bd0` (D); optimization and frequencies in `d4cf355`, `402afbc`, `15f8435`, `dcd94fe` (E); cases, samples and readings in `0d58852`, `02a7aa9`, `4f8eb05`, closure record and test decisions in `02ced41`, and the CI of the closure in `9e344e8` (F). Milestone accepted by the owner on 2026-12-30. |
| M11 | CCSD and CCSD(T) gradients | 2026-12-30 | | Owner decisions of 2026-12-30: forces for RHF, UHF and ROHF, each with and without a frozen core, with the closed-shell equations beside the spin blocks; full occupied and virtual blocks of the density of the triples, no division by differences of levels inside a space; HO2 of Watts, Gauss and Bartlett (1993) once as an outside check in part F; the technical choices and the six parts as recommended ([notes](docs/notes/cc/m11-cc-gradients-notes.md#scope)); parts A to D accepted, with the default threshold of the multipliers, the constants 1 and 1 per bohr of the noise and the factor 1 in the limit of the two passes of the triples; the defaults of CCSD stay. Of 2026-12-31: part E accepted; no request loosens the four thresholds of `mahoqc-cc-gradient`; a stretched N2 on an excited determinant is not measured again. Of 2027-01-01: two published numbers of HO2 that miss their limits are exceptions for these two alone; the published bond lengths of F2 are a weekly long check and no regression case; no automatic warning for a doubtful state. [Links to the records and what is open](docs/verification/cc-gradients.md#owner-acceptance). |

<a id="metric-step"></a>
## Metric step (between M9 and M10)

Started on 2026-12-26, after the closure of M9. It is a step over the programs of
M3, M4, M6, M7 and M9 and not a milestone: it has no row in the table and no tag. Its commits
carry `m010-dev`, the label of all commits from the closure of M9 until M10 closes; M10 starts after the step.
Owner decisions of 2026-12-26: a correction of the orthonormal vectors with an accurate
product and an empirical limit that contains the condition number of the overlap; a wider limit for five symmetry tests.
Part 1, the documents and the symbolic program, was written on 2026-12-26 by an AI agent, reviewed by a second and corrected after a judgement by a third.
Part 2, the code of `linalg`, `scf`, `symmetry`, `scf_gradient`, `posthf`, `ci`, `cc` and the applications with tests, manual pages and [records](docs/verification/scf.md#metric-results), was written the same day by an AI agent, reviewed by a second and corrected after a judgement by a third.
In binary64 SCF energies move by rounding only, up to 1.2e-13 hartree, and CI roots by up to about 2.3e-13, no stored reference changed, and the molecules that were refused run in binary64.
Part 3, six [regression cases](docs/verification/scf.md#metric-cases) with references from `da785da`, was written the same day by an AI agent, reviewed by a second and corrected after a judgement by a third. Part 4, the [closure run](docs/verification/scf.md#metric-closure) with the complete suites, butadiyne and the whole manual read again, followed the same day. The owner accepted six H atoms in place of butadiyne as a case. The owner accepted the step on 2026-12-27, with the tests above the target time as an exception for that run only.
