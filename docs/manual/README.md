# MahoQC user manual

Verified at M11

See the
[worked examples](getting-started.md), the [CI](../../samples/M000007/README.md),
[density matrix](../../samples/M000008/README.md), [coupled-cluster](../../samples/M000009/README.md), [MP2 gradient](../../samples/M000010/README.md) and [coupled-cluster gradient](../../samples/M000011/README.md) samples, and the verification records of
[M7](../verification/ci.md#regression-cases), [M8](../verification/rdm.md#record-part-f), [M9](../verification/cc.md#record-part-g), [M10](../verification/mp2-gradients.md#part-f) and [M11](../verification/cc-gradients.md#part-f).

This manual is for people who run the MahoQC executables. It describes what
each executable does, every input key, every output member, the side-car
files, warnings, errors and limits, and for every feature it links to the
equations that define it, to its design, to the published sources it rests
on, and to its verification record.

The manual describes; it does not define. The mathematics is defined in
[`docs/formulation/`](../formulation/README.md), the interfaces in
[`docs/design/`](../design/README.md), and the evidence is in
[`docs/verification/`](../verification/README.md). Where this manual and a
design document differ, the design document is authoritative; please report
the difference. The manual covers M0–M5 and [conventional MP2](mahoqc-mp2.md)
through M6 part E, plus [CI](mahoqc-ci.md) and [FCIDUMP export](mahoqc-fcidump.md)
through M7 part G and [CI density matrices](mahoqc-ci.md#reduced-density-matrices)
of M8 part F, and [coupled cluster](mahoqc-cc.md) through M9 part G and the later change of the [default of `cc_residual`](mahoqc-cc.md#input), and the correction and the limits for
[nearly dependent bases](mahoqc-scf.md#nearly-dependent-bases) of the [step between M9 and M10](../../ROADMAP.md#metric-step), at whose end the whole manual was read and its examples were
run again ([record](../verification/scf.md#metric-closure)). Added in M10: [ROHF in `mahoqc-mp2`](mahoqc-mp2.md#rohf-second-order-energy) and [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md), and MP2 in [`mahoqc-optimize`](mahoqc-optimize.md#optimization-with-mp2) and [`mahoqc-frequencies`](mahoqc-frequencies.md#frequencies-with-mp2). Added in M11: [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md) (part E, accepted by the owner on 2026-12-31), and CCSD and CCSD(T) in [`mahoqc-optimize`](mahoqc-optimize.md#optimization-with-cc) and [`mahoqc-frequencies`](mahoqc-frequencies.md#frequencies-with-cc) (part F, reviewed and judged, acceptance by the owner open). At M11 an AI agent read the manual and ran its examples and all samples again. Older paragraphs were not all read line by line, and seven pages were corrected afterwards and not read again; "Verified at M11" holds within these [limits](../verification/cc-gradients.md#review-f). Added in G4 of the [gausslet line](../../ROADMAP.md#gausslet-line): [`mahoqc-gausslet-scf`](mahoqc-gausslet-scf.md); at its exit review on 2026-12-30 the whole manual was read and its examples were run once more ([record](../verification/gausslet-executable.md#exit-review)). Added in G5: [`mahoqc-gausslet-mp2`](mahoqc-gausslet-mp2.md); at its exit review the examples of the whole manual were run again ([record](../verification/gausslet-mp2.md#exit-review)). Added in G6: [`mahoqc-gausslet-cc`](mahoqc-gausslet-cc.md); at its exit review the whole manual was read and its examples were run again ([record](../verification/gausslet-cc.md#exit-review)). Milestone status is tracked in
[`ROADMAP.md`](../../ROADMAP.md), not inferred from manual coverage.

<a id="how-to-read-it"></a>
## How to read it

1. [Installation](installation.md): requirements, build options, scalar types
   of a build, tests.
2. [Getting started](getting-started.md): RHF water from start to end.
3. The page of the executable you run, for its input keys and results.
4. [Input document](input-document.md) and [Outputs](outputs.md) for the
   rules all executables share; [Precision](precision.md) for the choice of
   scalar type; [Symmetry](symmetry.md) for the point-group options.

Each feature section of an executable page has three parts: **Details** (what
it computes), **Derivation** (equation IDs in `docs/formulation/` and
`docs/derivations/`, and the design document) and **Basis** (the published
sources from the [bibliography](../references/bibliography.md) and the
verification record).

<a id="pages"></a>
## Pages

| Page | Content |
| --- | --- |
| [installation.md](installation.md) | Requirements, CMake presets and options, scalar types, install layout, basis-set data, tests and labels |
| [getting-started.md](getting-started.md) | A complete RHF water run, reading results and side-cars, symmetry, restart |
| [input-document.md](input-document.md) | Invocation, JSON rules, `schema`, `system`, `numerics`, `output`, common errors |
| [outputs.md](outputs.md) | Output document, numbers and units, provenance, run record, error documents, side-car files |
| [precision.md](precision.md) | What each scalar type gives and costs, refused cases |
| [symmetry.md](symmetry.md) | Detection, projection, requested groups, subgroups, species labels, fixed occupations, descent |
| [mahoqc-system.md](mahoqc-system.md) | `mahoqc-system`: nuclear repulsion energy and electron counts (M1) |
| [mahoqc-integrals.md](mahoqc-integrals.md) | `mahoqc-integrals`: Gaussian basis and molecular integrals (M2) |
| [mahoqc-scf.md](mahoqc-scf.md) | `mahoqc-scf`: RHF, UHF, ROHF with DIIS, restart and symmetry (M3, M4) |
| [mahoqc-symmetry.md](mahoqc-symmetry.md) | `mahoqc-symmetry`: point groups, species, adapted basis (M4) |
| [mahoqc-scf-gradient.md](mahoqc-scf-gradient.md) | `mahoqc-scf-gradient`: the SCF of `mahoqc-scf` followed by the analytic RHF, UHF or ROHF nuclear gradient (M5 part B) |
| [mahoqc-ci.md](mahoqc-ci.md) | `mahoqc-ci`: spin-selected CIS, CISD, CASCI and full CI (M7 part F), reduced density matrices (M8 part E) |
| [mahoqc-fcidump.md](mahoqc-fcidump.md) | `mahoqc-fcidump`: export a CI Hamiltonian (M7 part F) |
| [mahoqc-mp2.md](mahoqc-mp2.md) | `mahoqc-mp2`: unscaled RHF or UHF MP2 energy, and since M10 the ROHF second-order energy, with optional frozen core ([M6](../../samples/M000006/README.md) and [M10 samples](../../samples/M000010/README.md)) |
| [mahoqc-mp2-gradient.md](mahoqc-mp2-gradient.md) | `mahoqc-mp2-gradient`: gradient and density matrices of the second-order energy of `mahoqc-mp2`, RHF, UHF and ROHF (M10 part D; gradients [compared with another program](mahoqc-mp2-gradient.md#compared-with) and accepted by the owner; [samples](../../samples/M000010/README.md)) |
| [mahoqc-cc.md](mahoqc-cc.md) | `mahoqc-cc`: CCSD and CCSD(T) energies for RHF, UHF and ROHF references with optional frozen core (M9 part F; [samples](../../samples/M000009/README.md)) |
| [mahoqc-cc-gradient.md](mahoqc-cc-gradient.md) | `mahoqc-cc-gradient`: gradient and density matrices of the CCSD and CCSD(T) energies of `mahoqc-cc`, RHF, UHF and ROHF (M11 part E; [samples](../../samples/M000011/README.md)) |
| [mahoqc-frequencies.md](mahoqc-frequencies.md) | `mahoqc-frequencies`: harmonic analysis of finite differences of Hartree–Fock gradients, with isotope overrides (M5 part D), since M10 of [MP2 gradients](mahoqc-frequencies.md#frequencies-with-mp2), and since M11 of [CCSD and CCSD(T) gradients](mahoqc-frequencies.md#frequencies-with-cc) |
| [mahoqc-optimize.md](mahoqc-optimize.md) | `mahoqc-optimize`: geometry optimization by trust-region BFGS in Cartesian coordinates with analytic Hartree–Fock gradients, with or without symmetry (M5 part C), since M10 with [MP2](mahoqc-optimize.md#optimization-with-mp2), and since M11 with [CCSD and CCSD(T)](mahoqc-optimize.md#optimization-with-cc) |
| [mahoqc-gausslet-scf.md](mahoqc-gausslet-scf.md) | `mahoqc-gausslet-scf`: closed-shell Hartree–Fock in a basis of gausslets, and export of its Hamiltonian (G4 part B; [samples](../../samples/G000004/README.md)) |
| [mahoqc-gausslet-mp2.md](mahoqc-gausslet-mp2.md) | `mahoqc-gausslet-mp2`: closed-shell second-order energy in the whole basis of a run of `mahoqc-gausslet-scf`, and an active space with its integrals (G5 parts C and D; [samples](../../samples/G000005/README.md); [errors](mahoqc-gausslet-mp2.md#measured-errors) measured for He, H2, Be and LiH only) |
| [mahoqc-gausslet-cc.md](mahoqc-gausslet-cc.md) | `mahoqc-gausslet-cc`: closed-shell CCSD in the whole basis from an active space of `mahoqc-gausslet-mp2`, with triples of the active space (G6 parts B and C; [samples](../../samples/G000006/README.md); [errors](mahoqc-gausslet-cc.md#measured-errors) measured for He, H2, Be and LiH only, for the last two partly estimated) |

<a id="features"></a>
## Features

| Feature | Milestone | Executable | Derivation | Sources | Verification |
| --- | --- | --- | --- | --- | --- |
| JSON input and output, side-car files, provenance | M0 | all ([Input](input-document.md), [Outputs](outputs.md)) | [`input-output-schema.md`](../design/input-output-schema.md), [`side-car-format.md`](../design/side-car-format.md) | [RFC 8259](../references/bibliography.md#rfc-8259), [FIPS 180-4](../references/bibliography.md#fips-180-4) | [`io.md`](../verification/io.md) |
| Scalar types `binary32`, `binary64`, `binary128`, `mpfr` | M0 | all ([Precision](precision.md)) | [`scalar-types.md`](../design/scalar-types.md), [`runtime-model.md`](../design/runtime-model.md) | [IEEE 754-2019](../references/bibliography.md#ieee-754-2019) | [`linalg.md`](../verification/linalg.md), [`io.md`](../verification/io.md) |
| Atomic units, CODATA 2022 constants | M0 | all | [`NOT-EQ-001`](../formulation/notation.md#not-eq-001), [`units-and-constants.md`](../design/units-and-constants.md) | [CODATA 2022](../references/bibliography.md#codata-2022) | [`system.md`](../verification/system.md#source-fidelity) |
| Molecular system, electron counts | M1 | [`mahoqc-system`](mahoqc-system.md#nuclear-repulsion-energy-and-electron-counts) | [`GEO-EQ-005`](../formulation/system/molecular-system.md#geo-eq-005)–[`GEO-EQ-012`](../formulation/system/molecular-system.md#geo-eq-012), [`electron-counts.md`](../derivations/system/electron-counts.md#geo-eq-151) | [IUPAC 2022](../references/bibliography.md#iupac-periodic-table-2022), [Loos 2026](../references/bibliography.md#loos-2026) | [`system.md`](../verification/system.md) |
| Nuclear repulsion energy | M1 | [`mahoqc-system`](mahoqc-system.md#nuclear-repulsion-energy-and-electron-counts) | [`GEO-EQ-004`](../formulation/system/molecular-system.md#geo-eq-004), [`nuclear-repulsion.md`](../derivations/system/nuclear-repulsion.md#geo-eq-109) | [CODATA 2022](../references/bibliography.md#codata-2022), [Loos 2026](../references/bibliography.md#loos-2026) | [`system.md`](../verification/system.md#nuclear-repulsion-oracles) |
| Gaussian basis functions, basis-set data | M2 | [`mahoqc-integrals`](mahoqc-integrals.md#gaussian-basis-functions) | [`GBS-EQ-001`](../formulation/basis/gaussian-basis.md#gbs-eq-001)–[`GBS-EQ-021`](../formulation/basis/gaussian-basis.md#gbs-eq-021), [`gaussian-basis-functions.md`](../derivations/basis/gaussian-basis-functions.md#gbs-eq-101) | [Helgaker et al. 2000](../references/bibliography.md#helgaker-jorgensen-olsen-mest), [Pritchard et al. 2019](../references/bibliography.md#pritchard-2019), [basis-set publications](../references/bibliography.md#basis-set-publications) | [`basis.md`](../verification/basis.md) |
| Overlap, kinetic, nuclear-attraction, electron-repulsion integrals; Boys function | M2 | [`mahoqc-integrals`](mahoqc-integrals.md#one--and-two-electron-integrals) | [`OVL-EQ-001`](../formulation/integrals/molecular-integrals.md#ovl-eq-001), [`KIN-EQ-001`](../formulation/integrals/molecular-integrals.md#kin-eq-001), [`NAI-EQ-001`](../formulation/integrals/molecular-integrals.md#nai-eq-001), [`ERI-EQ-001`](../formulation/integrals/molecular-integrals.md#eri-eq-001), [`BOY-EQ-001`](../formulation/integrals/boys-function.md#boy-eq-001) | [McMurchie and Davidson 1978](../references/bibliography.md#mcmurchie-davidson-1978), [Boys 1950](../references/bibliography.md#boys-1950) | [`integrals.md`](../verification/integrals.md) |
| RHF and UHF | M3 | [`mahoqc-scf`](mahoqc-scf.md#restricted-and-unrestricted-hartreefock) | [`RHF-EQ-001`](../formulation/scf/hartree-fock.md#rhf-eq-001), [`UHF-EQ-001`](../formulation/scf/hartree-fock.md#uhf-eq-001)–[`UHF-EQ-004`](../formulation/scf/hartree-fock.md#uhf-eq-004), [`SCF-EQ-001`](../formulation/scf/hartree-fock.md#scf-eq-001)–[`SCF-EQ-005`](../formulation/scf/hartree-fock.md#scf-eq-005) | [Roothaan 1951](../references/bibliography.md#roothaan-1951), [Hall 1951](../references/bibliography.md#hall-1951), [Pople and Nesbet 1954](../references/bibliography.md#pople-nesbet-1954) | [`scf.md`](../verification/scf.md) |
| Nearly dependent bases: corrected vectors, limits of the metric and symmetry tests | After M9 | all that run an SCF, and `mahoqc-symmetry` ([messages and remedies](mahoqc-scf.md#nearly-dependent-bases)) | [`SCF-EQ-006`](../formulation/scf/hartree-fock.md#scf-eq-006), [`SYM-EQ-111`](../derivations/symmetry/point-groups.md#sym-eq-111)–[`SYM-EQ-114`](../derivations/symmetry/point-groups.md#sym-eq-114), [`linear-algebra.md`](../design/linear-algebra.md#metric-orthonormality) | [Higham 2002](../references/bibliography.md#higham-2002), [Ogita et al. 2005](../references/bibliography.md#ogita-rump-oishi-2005), [Björck and Bowie 1971](../references/bibliography.md#bjorck-bowie-1971) | [`scf.md`](../verification/scf.md#metric-results) |
| ROHF | M3 | [`mahoqc-scf`](mahoqc-scf.md#restricted-open-shell-hartreefock) | [`ROH-EQ-001`](../formulation/scf/hartree-fock.md#roh-eq-001), [`ROH-EQ-002`](../formulation/scf/hartree-fock.md#roh-eq-002) | [Roothaan 1960](../references/bibliography.md#roothaan-1960) | [`scf.md`](../verification/scf.md#implementation-record-part-c) |
| DIIS | M3 | [`mahoqc-scf`](mahoqc-scf.md#diis-acceleration) | [`DII-EQ-001`](../formulation/scf/hartree-fock.md#dii-eq-001), [`DII-EQ-002`](../formulation/scf/hartree-fock.md#dii-eq-002) | [Pulay 1980](../references/bibliography.md#pulay-1980), [Pulay 1982](../references/bibliography.md#pulay-1982) | [`scf.md`](../verification/scf.md#implementation-record) |
| SCF restart and replay | M3 | [`mahoqc-scf`](mahoqc-scf.md#guess-and-restart) | [`scf.md`](../design/scf.md#restart-proposed-field-choices) (no new equation) | none (no published method; engineering feature) | [`scf.md`](../verification/scf.md) |
| Point-group detection, projection, species, adapted basis | M4 | [`mahoqc-symmetry`](mahoqc-symmetry.md#point-group-detection-and-projection), [`mahoqc-scf`](mahoqc-scf.md#symmetry-constrained-scf) | [`SYM-EQ-001`](../formulation/symmetry/point-groups.md#sym-eq-001)–[`SYM-EQ-011`](../formulation/symmetry/point-groups.md#sym-eq-011), [`point-groups.md`](../derivations/symmetry/point-groups.md#sym-eq-101) | [Beruski and Vidal 2014](../references/bibliography.md#beruski-vidal-2014), [Dixon 1967](../references/bibliography.md#dixon-1967), [Serre 1977](../references/bibliography.md#serre-1977) | [`symmetry.md`](../verification/symmetry.md) |
| Symmetry-constrained SCF, occupations, descent | M4 | [`mahoqc-scf`](mahoqc-scf.md#symmetry-constrained-scf) | [`SYM-EQ-010`](../formulation/symmetry/point-groups.md#sym-eq-010)–[`SYM-EQ-012`](../formulation/symmetry/point-groups.md#sym-eq-012) | [Dupuis and King 1977](../references/bibliography.md#dupuis-king-1977) | [`symmetry.md`](../verification/symmetry.md#implementation-record-part-c) |
| Derivative integrals | M5 A | library ([below](#library-level-features)); used by [`mahoqc-scf-gradient`](mahoqc-scf-gradient.md) | [`DRV-EQ-001`](../formulation/gradients/derivative-integrals.md#drv-eq-001)–[`DRV-EQ-008`](../formulation/gradients/derivative-integrals.md#drv-eq-008) | [Helgaker et al. 2000](../references/bibliography.md#helgaker-jorgensen-olsen-mest), [McMurchie and Davidson 1978](../references/bibliography.md#mcmurchie-davidson-1978) | [`gradients.md`](../verification/gradients.md#part-a-implementation-record) |
| Nuclear repulsion gradient | M5 A | library ([below](#library-level-features)); used by [`mahoqc-scf-gradient`](mahoqc-scf-gradient.md) | [`GRD-EQ-001`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-001) | [Helgaker et al. 2000](../references/bibliography.md#helgaker-jorgensen-olsen-mest), [Pulay 1969](../references/bibliography.md#pulay-1969) | [`gradients.md`](../verification/gradients.md#part-a-implementation-record) |
| Analytic RHF, UHF and ROHF gradients, energy-weighted density | M5 B | [`mahoqc-scf-gradient`](mahoqc-scf-gradient.md#analytic-hartreefock-gradient) | [`GRD-EQ-001`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-001)–[`GRD-EQ-003`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-003), [`GRD-EQ-005`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-005), [`DRV-EQ-001`](../formulation/gradients/derivative-integrals.md#drv-eq-001)–[`DRV-EQ-008`](../formulation/gradients/derivative-integrals.md#drv-eq-008), [`gradients.md`](../design/gradients.md#gradient) | [Pulay 1969](../references/bibliography.md#pulay-1969), [Helgaker et al. 2000](../references/bibliography.md#helgaker-jorgensen-olsen-mest) | [`gradients.md`](../verification/gradients.md#part-b-implementation-record) |
| Gradient of truncated retained spaces, gap failure | M5 B | [`mahoqc-scf-gradient`](mahoqc-scf-gradient.md#truncated-retained-spaces) | [`GRD-EQ-004`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-004), [`GRD-AS-002`](../derivations/gradients/hartree-fock-gradients.md#grd-as-002) | none (MahoQC derivation; [source fidelity](../verification/gradients.md#source-fidelity)) | [`gradients.md`](../verification/gradients.md#part-b-implementation-record) |
| Gradient sum rules and point-group covariance | M5 B | [`mahoqc-scf-gradient`](mahoqc-scf-gradient.md#sum-rules-and-symmetry-covariance) | [`GRD-EQ-006`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-006), [`GRD-EQ-007`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-007) | [Helgaker et al. 2000](../references/bibliography.md#helgaker-jorgensen-olsen-mest) | [`gradients.md`](../verification/gradients.md#part-b-implementation-record) |
| Finite-difference Hessian and harmonic modes | M5 D | [`mahoqc-frequencies`](mahoqc-frequencies.md) | [`FRQ-EQ-001`](../formulation/gradients/harmonic-frequencies.md#frq-eq-001)–[`FRQ-EQ-005`](../formulation/gradients/harmonic-frequencies.md#frq-eq-005) | [Pulay 1969](../references/bibliography.md#pulay-1969), [Wang et al. 2021](../references/bibliography.md#wang-2021), [Meija et al. 2016](../references/bibliography.md#meija-2016) | [Part D](../verification/gradients.md#part-d-implementation-record) |
| Geometry optimization: trust-region BFGS, convergence on forces and displacements | M5 C | [`mahoqc-optimize`](mahoqc-optimize.md#trust-region-bfgs-optimization) | [`OPT-EQ-003`](../formulation/gradients/geometry-optimization.md#opt-eq-003)–[`OPT-EQ-006`](../formulation/gradients/geometry-optimization.md#opt-eq-006), [`gradients.md`](../design/gradients.md#optimizer) | [Fletcher 1970](../references/bibliography.md#fletcher-1970), [Schlegel 1982](../references/bibliography.md#schlegel-1982), [Pulay 1969](../references/bibliography.md#pulay-1969) | [`gradients.md`](../verification/gradients.md#part-c-implementation-record) |
| CI and integral export | M7 F | [CI](mahoqc-ci.md), [FCIDUMP](mahoqc-fcidump.md) | [CI-EQ-004](../formulation/ci/ci.md#ci-eq-004), [CI-EQ-007](../formulation/ci/ci.md#ci-eq-007) | [Knowles and Handy 1989](../references/bibliography.md#knowles-1989) | [CI](../verification/ci.md) |
| Reduced density matrices of CI roots | M8 E | [`mahoqc-ci`](mahoqc-ci.md#reduced-density-matrices) | [`NOT-EQ-011`](../formulation/notation.md#not-eq-011), [`RDM-EQ-004`](../formulation/rdm/rdm.md#rdm-eq-004)–[`RDM-EQ-022`](../formulation/rdm/rdm.md#rdm-eq-022), [`rdm.md`](../design/rdm.md) | [Coleman 1963](../references/bibliography.md#coleman-1963), [Garrod and Percus 1964](../references/bibliography.md#garrod-percus-1964), [Zhao et al. 2004](../references/bibliography.md#zhao-2004) | [`rdm.md`](../verification/rdm.md#record-part-e) |
| Conventional MP2 | M6 D | [`mahoqc-mp2`](mahoqc-mp2.md#conventional-mp2) | [`MP2-EQ-007`](../formulation/mp2/mp2.md#mp2-eq-007) | [Pople et al. 1976](../references/bibliography.md#pople-binkley-seeger-1976) | [MP2](../verification/mp2.md) |
| Second-order energy of an ROHF determinant | M10 A0 | [`mahoqc-mp2`](mahoqc-mp2.md#rohf-second-order-energy) | [`MP2-EQ-009`](../formulation/mp2/mp2.md#mp2-eq-009)–[`MP2-EQ-014`](../formulation/mp2/mp2.md#mp2-eq-014) | [Lauderdale et al. 1991](../references/bibliography.md#lauderdale-1991), [Knowles et al. 1991](../references/bibliography.md#knowles-1991) | [MP2](../verification/mp2.md#rohf-step-2-results) |
| Gradient of the second-order energy | M10 D | [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md#second-order-gradient) | [`RSP-EQ-005`](../formulation/gradients/orbital-response.md#rsp-eq-005), [`RSP-EQ-016`](../formulation/gradients/rohf-response.md#rsp-eq-016), [`RSP-EQ-020`](../formulation/gradients/correlated-gradients.md#rsp-eq-020)–[`RSP-EQ-026`](../formulation/gradients/correlated-gradients.md#rsp-eq-026) | [Pople et al. 1979](../references/bibliography.md#pople-1979), [Handy and Schaefer 1984](../references/bibliography.md#handy-schaefer-1984), [Lauderdale et al. 1992](../references/bibliography.md#lauderdale-1992) | [MP2 gradients](../verification/mp2-gradients.md#part-d-step-2) |
| Density matrices of the second-order energy | M10 D | [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md#mp2-density-matrices) | [`MPG-EQ-011`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-011)–[`MPG-EQ-020`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-020) | [Salter et al. 1987](../references/bibliography.md#salter-1987), [Trucks et al. 1988](../references/bibliography.md#trucks-1988) | [MP2 gradients](../verification/mp2-gradients.md#part-d-results) |
| Optimization with the second-order energy | M10 E | [`mahoqc-optimize`](mahoqc-optimize.md#optimization-with-mp2) | [`PTH-EQ-001`](../formulation/gradients/correlated-paths.md#pth-eq-001)–[`PTH-EQ-006`](../formulation/gradients/correlated-paths.md#pth-eq-006) | [Handy et al. 1985](../references/bibliography.md#handy-1985), [Lauderdale et al. 1992](../references/bibliography.md#lauderdale-1992) | [MP2 gradients](../verification/mp2-gradients.md#part-e-step-2) |
| Frequencies with the second-order energy | M10 E | [`mahoqc-frequencies`](mahoqc-frequencies.md#frequencies-with-mp2) | [`PTH-EQ-001`](../formulation/gradients/correlated-paths.md#pth-eq-001)–[`PTH-EQ-005`](../formulation/gradients/correlated-paths.md#pth-eq-005) | [Handy et al. 1985](../references/bibliography.md#handy-1985), [Lauderdale et al. 1992](../references/bibliography.md#lauderdale-1992) | [MP2 gradients](../verification/mp2-gradients.md#part-e-step-2) |
| CCSD and CCSD(T) | M9 F | [`mahoqc-cc`](mahoqc-cc.md#ccsd) | [`CC-EQ-003`](../formulation/cc/cc.md#cc-eq-003)–[`CC-EQ-036`](../formulation/cc/cc.md#cc-eq-036), [`cc.md`](../design/cc.md) | [Purvis and Bartlett 1982](../references/bibliography.md#purvis-bartlett-1982), [Raghavachari et al. 1989](../references/bibliography.md#raghavachari-1989), [Watts et al. 1993](../references/bibliography.md#watts-1993) | [`cc.md`](../verification/cc.md) |
| Gradient of CCSD and CCSD(T) | M11 E | [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md#cc-gradient) | [`CCG-EQ-005`](../formulation/cc/ccsd-multipliers.md#ccg-eq-005), [`CCG-EQ-041`](../formulation/cc/triples-gradient.md#ccg-eq-041), [`CCG-EQ-064`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-064)–[`CCG-EQ-067`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-067) | [Salter et al. 1989](../references/bibliography.md#salter-1989), [Gauss et al. 1991](../references/bibliography.md#gauss-stanton-bartlett-1991), [Watts et al. 1993](../references/bibliography.md#watts-1993) | [CC gradients](../verification/cc-gradients.md#part-d-slopes) |
| Density matrices of CCSD and CCSD(T) | M11 E | [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md#cc-density-matrices) | [`CCG-EQ-061`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-061)–[`CCG-EQ-070`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-070) | [Salter et al. 1989](../references/bibliography.md#salter-1989), [Watts et al. 1993](../references/bibliography.md#watts-1993) | [CC gradients](../verification/cc-gradients.md#part-e-results) |
| Optimization with CCSD and CCSD(T) | M11 F | [`mahoqc-optimize`](mahoqc-optimize.md#optimization-with-cc) | [`CCG-EQ-067`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-067), [`PTH-EQ-001`](../formulation/gradients/correlated-paths.md#pth-eq-001)–[`PTH-EQ-006`](../formulation/gradients/correlated-paths.md#pth-eq-006) | [Salter et al. 1989](../references/bibliography.md#salter-1989), [Watts et al. 1993](../references/bibliography.md#watts-1993) | [CC gradients](../verification/cc-gradients.md#part-f-results) |
| Frequencies with CCSD and CCSD(T) | M11 F | [`mahoqc-frequencies`](mahoqc-frequencies.md#frequencies-with-cc) | [`CCG-EQ-067`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-067), [`PTH-EQ-001`](../formulation/gradients/correlated-paths.md#pth-eq-001)–[`PTH-EQ-005`](../formulation/gradients/correlated-paths.md#pth-eq-005) | [Salter et al. 1989](../references/bibliography.md#salter-1989), [Watts et al. 1993](../references/bibliography.md#watts-1993) | [CC gradients](../verification/cc-gradients.md#part-f-results) |
| Closed-shell Hartree–Fock with gausslets | G4 B | [`mahoqc-gausslet-scf`](mahoqc-gausslet-scf.md#gausslet-hartree-fock) | [`GPB-EQ-004`](../formulation/gausslet/product-basis.md#gpb-eq-004), [`GPB-EQ-006`](../formulation/gausslet/product-basis.md#gpb-eq-006), [`GRH-EQ-002`](../formulation/gausslet/gausslet-rhf.md#grh-eq-002)–[`GRH-EQ-009`](../formulation/gausslet/gausslet-rhf.md#grh-eq-009) | [White 2017](../references/bibliography.md#white-2017), [Evenbly and White 2018](../references/bibliography.md#evenbly-white-2018), [White and Stoudenmire 2019](../references/bibliography.md#white-stoudenmire-2019) | [G3](../verification/gausslet-rhf.md#e-shares), [G4](../verification/gausslet-executable.md#part-b-record) |
| Export of the gausslet Hamiltonian | G4 A and B | [`mahoqc-gausslet-scf`](mahoqc-gausslet-scf.md#export-of-the-hamiltonian) | [`GPB-EQ-001`](../formulation/gausslet/product-basis.md#gpb-eq-001), [`GRH-EQ-003`](../formulation/gausslet/gausslet-rhf.md#grh-eq-003), [`gausslet-executable.md`](../design/gausslet-executable.md#format) | [White 2026](../references/bibliography.md#white-2026) | [G4](../verification/gausslet-executable.md#part-a-record) |
| Second-order energy with gausslets | G5 C | [`mahoqc-gausslet-mp2`](mahoqc-gausslet-mp2.md#gausslet-mp2) | [`GMP-EQ-001`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-001)–[`GMP-EQ-010`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-010), [`GMP-EQ-014`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-014) | [Pople et al. 1976](../references/bibliography.md#pople-binkley-seeger-1976), [White and Stoudenmire 2019](../references/bibliography.md#white-stoudenmire-2019) | [G5](../verification/gausslet-mp2.md#part-c-record) |
| Active space of natural orbitals with gausslets | G5 C | [`mahoqc-gausslet-mp2`](mahoqc-gausslet-mp2.md#active-space) | [`GMP-EQ-011`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-011), [`GMP-EQ-012`](../formulation/gausslet/gausslet-mp2.md#gmp-eq-012) | [Trucks et al. 1988](../references/bibliography.md#trucks-1988), [White 2026](../references/bibliography.md#white-2026) | [G5](../verification/gausslet-mp2.md#part-b-record) |
| Coupled cluster with gausslets | G6 B | [`mahoqc-gausslet-cc`](mahoqc-gausslet-cc.md#gausslet-cc) | [`GCL-EQ-001`](../formulation/gausslet/gausslet-cc.md#gcl-eq-001)–[`GCL-EQ-010`](../formulation/gausslet/gausslet-cc.md#gcl-eq-010) | [Purvis and Bartlett 1982](../references/bibliography.md#purvis-bartlett-1982), [Raghavachari et al. 1989](../references/bibliography.md#raghavachari-1989), [White and Stoudenmire 2019](../references/bibliography.md#white-stoudenmire-2019) | [G6](../verification/gausslet-cc.md#part-b-record), [errors](../verification/gausslet-cc.md#part-c-results) |
| Version of a program, `--version` | M9 F | all ([Input](input-document.md#version)) | [`runtime-model.md`](../design/runtime-model.md#version-option) (no equation) | none (engineering feature) | [`cc.md`](../verification/cc.md#record-part-f) |
| Search subspace without rigid motions; symmetry-constrained optimization | M5 C | [`mahoqc-optimize`](mahoqc-optimize.md#search-subspace-rigid-motions-and-symmetry) | [`OPT-EQ-001`](../formulation/gradients/geometry-optimization.md#opt-eq-001), [`OPT-EQ-002`](../formulation/gradients/geometry-optimization.md#opt-eq-002), [`gradients.md`](../design/gradients.md#rigid-motion-vectors) | [Pulay 1969](../references/bibliography.md#pulay-1969), [Helgaker et al. 2000](../references/bibliography.md#helgaker-jorgensen-olsen-mest) | [`gradients.md`](../verification/gradients.md#part-c-implementation-record) |

<a id="library-level-features"></a>
## Library-level features (M5 part A)

Part A of milestone M5 added the derivative integrals and the nuclear
repulsion gradient to the `integrals` and `system` libraries. No executable
writes them on their own: since part B they are used by
[`mahoqc-scf-gradient`](mahoqc-scf-gradient.md), which reports the nuclear
repulsion term in `gradient_terms`, and since part C by
[`mahoqc-optimize`](mahoqc-optimize.md). [`mahoqc-frequencies`](mahoqc-frequencies.md)
uses them at the reference and the displaced geometries in part D ([`gradients.md`](../design/gradients.md#parts)).

<a id="details"></a>
### Details

- **Derivative integrals.** For one shell pair, the derivatives of the
  overlap and kinetic-energy integrals with respect to each of the two
  centers and the basis-function part of the nuclear attraction; for one
  shell pair and one nucleus, the operator-center term of the attraction; for
  one shell quartet, the derivatives of the electron-repulsion integrals at
  each of the four centers; Cartesian and solid-harmonic, all four scalar
  types. Every center is evaluated explicitly; the translational sum rules are
  checks, not shortcuts. The M2 range rules apply with one more angular order.
- **Nuclear repulsion gradient.** The gradient of the nuclear repulsion
  energy with respect to every nuclear coordinate, in hartree per bohr, with
  separate term and accumulator range checks. Even with finite energy,
  nuclear gradient overflow gives `invalid_input` at `system.geometry`,
  distinct from later [gradient arithmetic failures](mahoqc-scf-gradient.md#warnings-errors-and-exit-status).

<a id="derivation"></a>
### Derivation

- Derivative integrals: [`DRV-EQ-001`](../formulation/gradients/derivative-integrals.md#drv-eq-001)
  to [`DRV-EQ-008`](../formulation/gradients/derivative-integrals.md#drv-eq-008),
  derived in [`DRV-EQ-101`](../derivations/gradients/derivative-integrals.md#drv-eq-101)
  to [`DRV-EQ-108`](../derivations/gradients/derivative-integrals.md#drv-eq-108).
- Nuclear repulsion gradient: [`GRD-EQ-001`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-001),
  derived in [`GRD-EQ-110`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-110).
- Design: [`docs/design/gradients.md`](../design/gradients.md#derivative-integrals)
  (part A and its [clarifications](../design/gradients.md#part-a-clarifications)),
  and the error table of [`docs/design/system.md`](../design/system.md#validation-and-errors).
- Symbolic verification: [`tools/symbolic/verify_derivative_integrals.py`](../../tools/symbolic/verify_derivative_integrals.py).

<a id="basis"></a>
### Basis

- T. Helgaker, P. Jørgensen and J. Olsen, *Molecular Electronic-Structure
  Theory*, Wiley (2000), Sections 9.2–9.4 and 9.9, DOI
  [`10.1002/9781119019572`](https://doi.org/10.1002/9781119019572)
  ([bibliography](../references/bibliography.md#helgaker-jorgensen-olsen-mest)).
- L. E. McMurchie and E. R. Davidson (1978), DOI
  [`10.1016/0021-9991(78)90092-x`](https://doi.org/10.1016/0021-9991(78)90092-x)
  ([bibliography](../references/bibliography.md#mcmurchie-davidson-1978)), the
  Hermite route reused for the raised and lowered functions.
- P. Pulay, Ab initio calculation of force constants and equilibrium
  geometries in polyatomic molecules. I. Theory, *Mol. Phys.* 17, 197–204
  (1969), DOI [`10.1080/00268976900100941`](https://doi.org/10.1080/00268976900100941)
  ([bibliography](../references/bibliography.md#pulay-1969)).
- Verification record: [`docs/verification/gradients.md`](../verification/gradients.md#part-a-implementation-record)
  (exact symbolic checks, an independent finite-difference oracle built on a
  different integral route, sum rules, precision per type).

<a id="checks-of-this-manual"></a>
## Checks of this manual

[`tools/check-manual.py`](../../tools/check-manual.py) fails when an
executable under `apps/` has no page here; when a key path found in the
validation allow-lists of an executable and its linked modules
is not documented in the Input section of its page; when a feature (a section
with Details) lacks its own Derivation and Basis subsections or their links;
when a page does not record the milestone of its last verification
("Verified at M*n*") or records one older than the latest milestone marked
Done in [`ROADMAP.md`](../../ROADMAP.md); or when a linked equation, sample,
regression case or source no longer exists. It runs with the other repository checks in
[`tools/check-repository-policy.sh`](../../tools/check-repository-policy.sh)
(CTest `repository-policy`, required by every CI job that runs tests except the two long ones); its own tests are
[`tests/test_check_manual.py`](../../tests/test_check_manual.py)
(CTest `manual-checker-tests`).

Use `python3 tools/check-manual.py --list-keys` to audit the paths. This
static scan handles scoped string constants, literal lists in braced
range-for loops and locations passed by callers. It is not a C++ parser
or proof that every possible input is covered.
