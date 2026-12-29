# Derivation map

This map records the path from permitted sources to implementation and
independent verification. A topic is `Verified` only when its derivation and
verification records are complete.

| Topic | Source references | Notes | Derivation | Normative equations | Symbolic verification | Design | Implementation | Tests | Verification | Status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Notation | — | — | — | [`notation.md`](../formulation/notation.md) | — | [`code-naming.md`](../design/code-naming.md) | — | — | — | Normative |
| Elements and nuclear charges | [IUPAC 2022](../references/bibliography.md#iupac-periodic-table-2022) | [M1 notes](../notes/system/m1-system-notes.md) | — (definition) | [`GEO-DEF-001`](../formulation/system/molecular-system.md#geo-def-001), [`GEO-EQ-001`](../formulation/system/molecular-system.md#geo-eq-001) | — | [`system.md`](../design/system.md#element-table) | [`elements.cpp`](../../modules/system/src/elements.cpp) | [`test_elements.cpp`](../../modules/system/tests/test_elements.cpp) | [Record](../verification/system.md#implementation-record) | Implemented |
| Internuclear distance and nuclear repulsion energy | [CODATA 2022](../references/bibliography.md#codata-2022), [Loos (2026)](../references/bibliography.md#loos-2026) | [M1 notes](../notes/system/m1-system-notes.md) | [`nuclear-repulsion.md`](../derivations/system/nuclear-repulsion.md): [`GEO-EQ-101`](../derivations/system/nuclear-repulsion.md#geo-eq-101)–[`GEO-EQ-109`](../derivations/system/nuclear-repulsion.md#geo-eq-109) | [`GEO-EQ-002`](../formulation/system/molecular-system.md#geo-eq-002)–[`GEO-EQ-004`](../formulation/system/molecular-system.md#geo-eq-004) | [`verify_system.py`](../../tools/symbolic/verify_system.py) (GEO-TR-001, GEO-TR-002) | [`system.md`](../design/system.md#evaluation) | [`molecule.hpp`](../../modules/system/include/mahoqc/system/molecule.hpp), [`mahoqc-system`](../../apps/system/main.cpp) | [`test_molecule.cpp`](../../modules/system/tests/test_molecule.cpp), [`test_binary32_adequacy.cpp`](../../modules/system/tests/test_binary32_adequacy.cpp), [`test_mahoqc_system.py`](../../apps/system/tests/test_mahoqc_system.py), [`regressions/M000001/`](../../regressions/M000001/README.md) | [Record](../verification/system.md#nuclear-repulsion-oracles) | Implemented |
| Electron count and spin counts | [Loos (2026)](../references/bibliography.md#loos-2026) | [M1 notes](../notes/system/m1-system-notes.md) | [`electron-counts.md`](../derivations/system/electron-counts.md): [`GEO-EQ-151`](../derivations/system/electron-counts.md#geo-eq-151)–[`GEO-EQ-171`](../derivations/system/electron-counts.md#geo-eq-171) | [`GEO-EQ-005`](../formulation/system/molecular-system.md#geo-eq-005)–[`GEO-EQ-012`](../formulation/system/molecular-system.md#geo-eq-012) | [`verify_system.py`](../../tools/symbolic/verify_system.py) (GEO-TR-003 to GEO-TR-005) | [`system.md`](../design/system.md#validation-and-errors) | [`electron_counts.cpp`](../../modules/system/src/electron_counts.cpp) | [`test_electron_counts.cpp`](../../modules/system/tests/test_electron_counts.cpp), [`regressions/M000001/`](../../regressions/M000001/README.md) | [Record](../verification/system.md#implementation-record) | Implemented |
| Primitive and contracted Cartesian Gaussians, normalization | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest), [McMurchie and Davidson (1978)](../references/bibliography.md#mcmurchie-davidson-1978), [Obara and Saika (1986)](../references/bibliography.md#obara-saika-1986), [Loos (2026)](../references/bibliography.md#loos-2026) | [M2 notes](../notes/integrals/m2-integrals-notes.md) | [`gaussian-basis-functions.md`](../derivations/basis/gaussian-basis-functions.md): [`GBS-EQ-101`](../derivations/basis/gaussian-basis-functions.md#gbs-eq-101)–[`GBS-EQ-107`](../derivations/basis/gaussian-basis-functions.md#gbs-eq-107) | [`GBS-EQ-001`](../formulation/basis/gaussian-basis.md#gbs-eq-001)–[`GBS-EQ-008`](../formulation/basis/gaussian-basis.md#gbs-eq-008), [`GBS-EQ-018`](../formulation/basis/gaussian-basis.md#gbs-eq-018)–[`GBS-EQ-021`](../formulation/basis/gaussian-basis.md#gbs-eq-021) | [`verify_gaussian_basis.py`](../../tools/symbolic/verify_gaussian_basis.py) (GBS-TR-001, GBS-TR-002) | [`basis.md`](../design/basis.md#normalization) | [`components.hpp`](../../modules/basis/include/mahoqc/basis/components.hpp), [`normalization.hpp`](../../modules/basis/include/mahoqc/basis/normalization.hpp), [`basis_set.hpp`](../../modules/basis/include/mahoqc/basis/basis_set.hpp) | [`test_components.cpp`](../../modules/basis/tests/test_components.cpp), [`test_basis_set.cpp`](../../modules/basis/tests/test_basis_set.cpp); self-overlap through the integrals: [`test_contracted.cpp`](../../modules/integrals/tests/test_contracted.cpp), [`test_invariants.cpp`](../../modules/integrals/tests/test_invariants.cpp); regression cases [`regressions/M000002/`](../../regressions/M000002/README.md) (`results.basis` compared exactly) | [Record](../verification/basis.md#implementation-record) | Implemented (M2 part A); self-overlap through the integrals checked (M2 part B) |
| Real solid harmonics and the Cartesian-to-solid-harmonic transformation | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest) | [M2 notes](../notes/integrals/m2-integrals-notes.md) | [`gaussian-basis-functions.md`](../derivations/basis/gaussian-basis-functions.md): [`GBS-EQ-108`](../derivations/basis/gaussian-basis-functions.md#gbs-eq-108)–[`GBS-EQ-119`](../derivations/basis/gaussian-basis-functions.md#gbs-eq-119) | [`GBS-EQ-009`](../formulation/basis/gaussian-basis.md#gbs-eq-009)–[`GBS-EQ-017`](../formulation/basis/gaussian-basis.md#gbs-eq-017) | [`verify_gaussian_basis.py`](../../tools/symbolic/verify_gaussian_basis.py) (GBS-TR-003 to GBS-TR-005) | [`basis.md`](../design/basis.md#solid-harmonic-transformation) | [`solid_harmonics.hpp`](../../modules/basis/include/mahoqc/basis/solid_harmonics.hpp), [`solid_harmonics.cpp`](../../modules/basis/src/solid_harmonics.cpp) | [`test_components.cpp`](../../modules/basis/tests/test_components.cpp); regression cases [`regressions/M000002/`](../../regressions/M000002/README.md) (solid-harmonic arrays) | [Record](../verification/basis.md#implementation-record) | Implemented (M2 part A); compared with MEST Table 6.3 by a reviewer on 2026-12-09: all 25 polynomials for $\ell \le 4$ agree ([source fidelity](../verification/basis.md#source-fidelity)) |
| Basis-set data from the Basis Set Exchange | [Pritchard et al. (2019)](../references/bibliography.md#pritchard-2019) (data; format from the authorized schema and format documentation of the Basis Set Exchange, schema version 0.1 consulted 2026-12-10; redistribution terms checked at import); the original publications of each set, listed in its [provenance record](../../modules/basis/data/bse/README.md) | [M2 notes](../notes/integrals/m2-integrals-notes.md) | — | [`GBS-AS-001`](../formulation/basis/gaussian-basis.md#gbs-as-001), [`GBS-DEF-001`](../formulation/basis/gaussian-basis.md#gbs-def-001), [`GBS-DEF-002`](../formulation/basis/gaussian-basis.md#gbs-def-002) | — | [`basis.md`](../design/basis.md#basis-set-data) (part C: data directory read at run time, adopted by the owner on 2026-12-10) | [`basis_data.cpp`](../../modules/basis/src/basis_data.cpp), [`data_directory.cpp`](../../modules/basis/src/data_directory.cpp), [`mahoqc-integrals`](../../apps/integrals/main.cpp), [`MahoqcInstallDirs.cmake`](../../cmake/MahoqcInstallDirs.cmake), [`MahoqcDataMirror.cmake`](../../cmake/MahoqcDataMirror.cmake); import [`import-basis-set.py`](../../tools/import-basis-set.py); data [`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md) | [`test_basis_set.cpp`](../../modules/basis/tests/test_basis_set.cpp), [`test_data_directory.cpp`](../../modules/basis/tests/test_data_directory.cpp), [`check-basis-data.py`](../../tools/check-basis-data.py), [`test_import_basis_set.py`](../../tests/test_import_basis_set.py), [`test_basis_data_installation.py`](../../tests/test_basis_data_installation.py), [`test_mahoqc_integrals.py`](../../apps/integrals/tests/test_mahoqc_integrals.py); regression cases [`regressions/M000002/`](../../regressions/M000002/README.md) with STO-3G, 6-31G, and cc-pVDZ (`results.basis` and the data-file record) | [Record](../verification/basis.md#implementation-record-part-c) | Reader of the run-time data directory implemented (M2 part C); STO-3G, 6-31G, cc-pVDZ, 6-31G\*, version 1, imported 2026-12-10; [source fidelity of the imported data](../verification/basis.md#source-fidelity-of-imported-data) recorded for H and O (STO-3G, 6-31G, 6-31G\* agree; cc-pVDZ compared in part, one difference unresolved, committed unchanged by owner decision of 2026-12-10) |
| Gaussian product rule | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest), [Boys (1950)](../references/bibliography.md#boys-1950), [Loos (2026)](../references/bibliography.md#loos-2026) | [M2 notes](../notes/integrals/m2-integrals-notes.md) | [`hermite-gaussians.md`](../derivations/integrals/hermite-gaussians.md): [`GPT-EQ-101`](../derivations/integrals/hermite-gaussians.md#gpt-eq-101)–[`GPT-EQ-103`](../derivations/integrals/hermite-gaussians.md#gpt-eq-103) | [`GPT-EQ-001`](../formulation/integrals/molecular-integrals.md#gpt-eq-001)–[`GPT-EQ-005`](../formulation/integrals/molecular-integrals.md#gpt-eq-005) | [`verify_hermite.py`](../../tools/symbolic/verify_hermite.py) (GPT-TR-001) | [`integrals.md`](../design/integrals.md#evaluation-order) | [`integrals.hpp`](../../modules/integrals/include/mahoqc/integrals/integrals.hpp), [`range.hpp`](../../modules/integrals/include/mahoqc/integrals/range.hpp), [`mcmurchie_davidson.hpp`](../../modules/integrals/src/mcmurchie_davidson.hpp), [`mahoqc-integrals`](../../apps/integrals/main.cpp) | [`test_primitive.cpp`](../../modules/integrals/tests/test_primitive.cpp), [`test_contracted.cpp`](../../modules/integrals/tests/test_contracted.cpp), [`test_invariants.cpp`](../../modules/integrals/tests/test_invariants.cpp), [`test_range.cpp`](../../modules/integrals/tests/test_range.cpp), [`test_mahoqc_integrals.py`](../../apps/integrals/tests/test_mahoqc_integrals.py); references [`integrals-test-values.py`](../../tools/reference/integrals-test-values.py), bounds [`integral_bounds.py`](../../tools/reference/integral_bounds.py) | [Record](../verification/integrals.md#implementation-record) | Implemented and symbolically verified (M2 part B); regression cases [`regressions/M000002/`](../../regressions/M000002/README.md) (M2 part C) |
| Hermite Gaussians and expansion coefficients | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest), [McMurchie and Davidson (1978)](../references/bibliography.md#mcmurchie-davidson-1978) | [M2 notes](../notes/integrals/m2-integrals-notes.md) | [`hermite-gaussians.md`](../derivations/integrals/hermite-gaussians.md): [`HER-EQ-101`](../derivations/integrals/hermite-gaussians.md#her-eq-101)–[`HER-EQ-111`](../derivations/integrals/hermite-gaussians.md#her-eq-111) | [`HER-EQ-001`](../formulation/integrals/molecular-integrals.md#her-eq-001)–[`HER-EQ-009`](../formulation/integrals/molecular-integrals.md#her-eq-009) | [`verify_hermite.py`](../../tools/symbolic/verify_hermite.py) (HER-TR-001 to HER-TR-003) | [`integrals.md`](../design/integrals.md#evaluation-order) | [`integrals.hpp`](../../modules/integrals/include/mahoqc/integrals/integrals.hpp), [`range.hpp`](../../modules/integrals/include/mahoqc/integrals/range.hpp), [`mcmurchie_davidson.hpp`](../../modules/integrals/src/mcmurchie_davidson.hpp), [`mahoqc-integrals`](../../apps/integrals/main.cpp) | [`test_primitive.cpp`](../../modules/integrals/tests/test_primitive.cpp), [`test_contracted.cpp`](../../modules/integrals/tests/test_contracted.cpp), [`test_invariants.cpp`](../../modules/integrals/tests/test_invariants.cpp), [`test_range.cpp`](../../modules/integrals/tests/test_range.cpp), [`test_mahoqc_integrals.py`](../../apps/integrals/tests/test_mahoqc_integrals.py); references [`integrals-test-values.py`](../../tools/reference/integrals-test-values.py), bounds [`integral_bounds.py`](../../tools/reference/integral_bounds.py) | [Record](../verification/integrals.md#implementation-record) | Implemented and symbolically verified (M2 part B); regression cases [`regressions/M000002/`](../../regressions/M000002/README.md) (M2 part C) |
| Overlap and kinetic-energy integrals | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest), [McMurchie and Davidson (1978)](../references/bibliography.md#mcmurchie-davidson-1978), [Boys (1950)](../references/bibliography.md#boys-1950), [Loos (2026)](../references/bibliography.md#loos-2026) | [M2 notes](../notes/integrals/m2-integrals-notes.md) | [`one-electron-integrals.md`](../derivations/integrals/one-electron-integrals.md): [`OVL-EQ-101`](../derivations/integrals/one-electron-integrals.md#ovl-eq-101), [`KIN-EQ-101`](../derivations/integrals/one-electron-integrals.md#kin-eq-101)–[`KIN-EQ-103`](../derivations/integrals/one-electron-integrals.md#kin-eq-103) | [`OVL-EQ-001`](../formulation/integrals/molecular-integrals.md#ovl-eq-001)–[`OVL-EQ-003`](../formulation/integrals/molecular-integrals.md#ovl-eq-003), [`KIN-EQ-001`](../formulation/integrals/molecular-integrals.md#kin-eq-001)–[`KIN-EQ-003`](../formulation/integrals/molecular-integrals.md#kin-eq-003) | [`verify_integrals.py`](../../tools/symbolic/verify_integrals.py) (OVL-TR-001, KIN-TR-001) | [`integrals.md`](../design/integrals.md#evaluation-order) | [`integrals.hpp`](../../modules/integrals/include/mahoqc/integrals/integrals.hpp), [`range.hpp`](../../modules/integrals/include/mahoqc/integrals/range.hpp), [`mcmurchie_davidson.hpp`](../../modules/integrals/src/mcmurchie_davidson.hpp), [`mahoqc-integrals`](../../apps/integrals/main.cpp) | [`test_primitive.cpp`](../../modules/integrals/tests/test_primitive.cpp), [`test_contracted.cpp`](../../modules/integrals/tests/test_contracted.cpp), [`test_invariants.cpp`](../../modules/integrals/tests/test_invariants.cpp), [`test_range.cpp`](../../modules/integrals/tests/test_range.cpp), [`test_mahoqc_integrals.py`](../../apps/integrals/tests/test_mahoqc_integrals.py); references [`integrals-test-values.py`](../../tools/reference/integrals-test-values.py), bounds [`integral_bounds.py`](../../tools/reference/integral_bounds.py) | [Record](../verification/integrals.md#implementation-record) | Implemented and symbolically verified (M2 part B); regression cases [`regressions/M000002/`](../../regressions/M000002/README.md) (M2 part C) |
| Hermite Coulomb integrals and nuclear-attraction integrals | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest), [McMurchie and Davidson (1978)](../references/bibliography.md#mcmurchie-davidson-1978), [Boys (1950)](../references/bibliography.md#boys-1950), [Loos (2026)](../references/bibliography.md#loos-2026) | [M2 notes](../notes/integrals/m2-integrals-notes.md) | [`one-electron-integrals.md`](../derivations/integrals/one-electron-integrals.md): [`HER-EQ-151`](../derivations/integrals/one-electron-integrals.md#her-eq-151)–[`HER-EQ-154`](../derivations/integrals/one-electron-integrals.md#her-eq-154), [`NAI-EQ-101`](../derivations/integrals/one-electron-integrals.md#nai-eq-101), [`NAI-EQ-102`](../derivations/integrals/one-electron-integrals.md#nai-eq-102) | [`HER-EQ-010`](../formulation/integrals/molecular-integrals.md#her-eq-010)–[`HER-EQ-013`](../formulation/integrals/molecular-integrals.md#her-eq-013), [`NAI-EQ-001`](../formulation/integrals/molecular-integrals.md#nai-eq-001), [`NAI-EQ-002`](../formulation/integrals/molecular-integrals.md#nai-eq-002) | [`verify_integrals.py`](../../tools/symbolic/verify_integrals.py) (HER-TR-004, HER-TR-005, NAI-TR-001) | [`integrals.md`](../design/integrals.md#evaluation-order) | [`integrals.hpp`](../../modules/integrals/include/mahoqc/integrals/integrals.hpp), [`range.hpp`](../../modules/integrals/include/mahoqc/integrals/range.hpp), [`mcmurchie_davidson.hpp`](../../modules/integrals/src/mcmurchie_davidson.hpp), [`mahoqc-integrals`](../../apps/integrals/main.cpp) | [`test_primitive.cpp`](../../modules/integrals/tests/test_primitive.cpp), [`test_contracted.cpp`](../../modules/integrals/tests/test_contracted.cpp), [`test_invariants.cpp`](../../modules/integrals/tests/test_invariants.cpp), [`test_range.cpp`](../../modules/integrals/tests/test_range.cpp), [`test_mahoqc_integrals.py`](../../apps/integrals/tests/test_mahoqc_integrals.py); references [`integrals-test-values.py`](../../tools/reference/integrals-test-values.py), bounds [`integral_bounds.py`](../../tools/reference/integral_bounds.py) | [Record](../verification/integrals.md#implementation-record) | Implemented and symbolically verified (M2 part B); regression cases [`regressions/M000002/`](../../regressions/M000002/README.md) (M2 part C) |
| Electron-repulsion integrals | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest), [McMurchie and Davidson (1978)](../references/bibliography.md#mcmurchie-davidson-1978), [Boys (1950)](../references/bibliography.md#boys-1950), [Loos (2026)](../references/bibliography.md#loos-2026); oracle: [Obara and Saika (1986)](../references/bibliography.md#obara-saika-1986), [Head-Gordon and Pople (1988)](../references/bibliography.md#head-gordon-pople-1988) | [M2 notes](../notes/integrals/m2-integrals-notes.md) | [`electron-repulsion.md`](../derivations/integrals/electron-repulsion.md): [`ERI-EQ-101`](../derivations/integrals/electron-repulsion.md#eri-eq-101)–[`ERI-EQ-108`](../derivations/integrals/electron-repulsion.md#eri-eq-108) | [`ERI-EQ-001`](../formulation/integrals/molecular-integrals.md#eri-eq-001)–[`ERI-EQ-005`](../formulation/integrals/molecular-integrals.md#eri-eq-005) | [`verify_integrals.py`](../../tools/symbolic/verify_integrals.py) (ERI-TR-001, ERI-TR-003; ERI-TR-002 by the oracles) | [`integrals.md`](../design/integrals.md#evaluation-order) | [`integrals.hpp`](../../modules/integrals/include/mahoqc/integrals/integrals.hpp), [`range.hpp`](../../modules/integrals/include/mahoqc/integrals/range.hpp), [`mcmurchie_davidson.hpp`](../../modules/integrals/src/mcmurchie_davidson.hpp), [`mahoqc-integrals`](../../apps/integrals/main.cpp) | [`test_primitive.cpp`](../../modules/integrals/tests/test_primitive.cpp), [`test_contracted.cpp`](../../modules/integrals/tests/test_contracted.cpp), [`test_invariants.cpp`](../../modules/integrals/tests/test_invariants.cpp), [`test_range.cpp`](../../modules/integrals/tests/test_range.cpp), [`test_mahoqc_integrals.py`](../../apps/integrals/tests/test_mahoqc_integrals.py); references [`integrals-test-values.py`](../../tools/reference/integrals-test-values.py), bounds [`integral_bounds.py`](../../tools/reference/integral_bounds.py) | [Record](../verification/integrals.md#implementation-record) | Implemented and symbolically verified (M2 part B); regression cases [`regressions/M000002/`](../../regressions/M000002/README.md) (M2 part C) |
| Independent integral oracles (M2 part B verification) | [Obara and Saika (1986)](../references/bibliography.md#obara-saika-1986), [Head-Gordon and Pople (1988)](../references/bibliography.md#head-gordon-pople-1988), [Boys (1950)](../references/bibliography.md#boys-1950) | [M2 notes](../notes/integrals/m2-integrals-notes.md) (check 3) | [`one-electron-integrals.md`](../derivations/integrals/one-electron-integrals.md): [`HER-EQ-151`](../derivations/integrals/one-electron-integrals.md#her-eq-151), [`KIN-EQ-103`](../derivations/integrals/one-electron-integrals.md#kin-eq-103); [`electron-repulsion.md`](../derivations/integrals/electron-repulsion.md): [`ERI-EQ-106`](../derivations/integrals/electron-repulsion.md#eri-eq-106) | integrals defined by [`OVL-EQ-003`](../formulation/integrals/molecular-integrals.md#ovl-eq-003), [`KIN-EQ-003`](../formulation/integrals/molecular-integrals.md#kin-eq-003), [`NAI-EQ-002`](../formulation/integrals/molecular-integrals.md#nai-eq-002), [`ERI-EQ-004`](../formulation/integrals/molecular-integrals.md#eri-eq-004), [`ERI-EQ-005`](../formulation/integrals/molecular-integrals.md#eri-eq-005); functions [`GBS-EQ-001`](../formulation/basis/gaussian-basis.md#gbs-eq-001)–[`GBS-EQ-006`](../formulation/basis/gaussian-basis.md#gbs-eq-006); Boys [`BOY-EQ-001`](../formulation/integrals/boys-function.md#boy-eq-001), [`BOY-EQ-002`](../formulation/integrals/boys-function.md#boy-eq-002), [`BOY-EQ-008`](../formulation/integrals/boys-function.md#boy-eq-008), [`BOY-EQ-016`](../formulation/integrals/boys-function.md#boy-eq-016) | — (cross-checked numerically by the self-check) | [Independent oracles](../verification/integrals.md#independent-oracles) | [`integral-oracles.py`](../../tools/reference/integral-oracles.py), [`integral_oracles/`](../../tools/reference/integral_oracles/__init__.py) | `integral-oracles-selfcheck` (CTest, `--self-check --quick`, `--jobs 2`) and `integral-oracles-selfcheck-full` (`--self-check`, `--jobs 6`), both with the label `long`, registered only with `-DMAHOQC_ENABLE_LONG_TESTS=ON` (`ctest -L long`), skip 77 without SymPy/mpmath | [Record](../verification/integrals.md#source-fidelity) (term-by-term review 2026-12-09; planted-error tests) | Implemented; reviewed; Medium/Low findings fixed |
| Boys function: recursion, series, asymptotic expansion, error bounds | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest), [Boys (1950)](../references/bibliography.md#boys-1950), [McMurchie and Davidson (1978)](../references/bibliography.md#mcmurchie-davidson-1978), [Loos (2026)](../references/bibliography.md#loos-2026) | [M2 notes](../notes/integrals/m2-integrals-notes.md) | [`boys-function.md`](../derivations/integrals/boys-function.md): [`BOY-EQ-101`](../derivations/integrals/boys-function.md#boy-eq-101)–[`BOY-EQ-115`](../derivations/integrals/boys-function.md#boy-eq-115) | [`BOY-EQ-001`](../formulation/integrals/boys-function.md#boy-eq-001)–[`BOY-EQ-017`](../formulation/integrals/boys-function.md#boy-eq-017) | [`verify_boys.py`](../../tools/symbolic/verify_boys.py) (BOY-TR-001 to BOY-TR-005) | [`integrals.md`](../design/integrals.md#boys-function) | [`boys.hpp`](../../modules/integrals/include/mahoqc/integrals/boys.hpp) | [`test_boys.cpp`](../../modules/integrals/tests/test_boys.cpp) | [Record](../verification/integrals.md#implementation-record) | Implemented (M2 part A) |

## Hartree–Fock (M3)

| Topic | Source references | Notes | Derivation | Normative equations | Symbolic verification | Design | Implementation | Tests | Verification | Status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| RHF and density contraction (M3 A) | [Roothaan (1951)](../references/bibliography.md#roothaan-1951), [Hall (1951)](../references/bibliography.md#hall-1951), [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest), [Loos (2026)](../references/bibliography.md#loos-2026) | [M3 notes](../notes/scf/m3-scf-notes.md) | [Determinant expectation](../derivations/scf/hartree-fock.md#determinant-expectation-and-density-contraction), [RHF variation](../derivations/scf/hartree-fock.md#rhf-variation-and-canonical-orbitals) | [`SCF-EQ-001`](../formulation/scf/hartree-fock.md#scf-eq-001), [`RHF-EQ-001`](../formulation/scf/hartree-fock.md#rhf-eq-001)–[`RHF-EQ-002`](../formulation/scf/hartree-fock.md#rhf-eq-002) | [`verify_rhf.py`](../../tools/symbolic/verify_rhf.py) | [SCF design](../design/scf.md) | [`scf.cpp`](../../modules/scf/src/scf.cpp), [`mahoqc-scf`](../../apps/scf/main.cpp) | [Typed tests](../../modules/scf/tests/test_scf.cpp), [executable tests](../../apps/scf/tests/test_mahoqc_scf.py), [paired oracle](../../tools/reference/scf-paired-oracle.py) | [Implementation record](../verification/scf.md#implementation-record) | Implemented (M3 A) |
| Canonical orthogonalization and stationarity (M3 A) | Independent spectral reduction and orbital variation; [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest) for density identities | [M3 notes](../notes/scf/m3-scf-notes.md) | [Retained-space derivation](../derivations/scf/hartree-fock.md#orthogonalization-truncation-and-stationarity) | [`SCF-EQ-002`](../formulation/scf/hartree-fock.md#scf-eq-002)–[`SCF-EQ-005`](../formulation/scf/hartree-fock.md#scf-eq-005) | [`verify_rhf.py`](../../tools/symbolic/verify_rhf.py) | [Eigenproblems](../design/scf.md#eigenproblems-and-overlap) | [`scf.cpp`](../../modules/scf/src/scf.cpp) | [Typed tests](../../modules/scf/tests/test_scf.cpp), [executable tests](../../apps/scf/tests/test_mahoqc_scf.py) | [Implementation record](../verification/scf.md#implementation-record) | Implemented (M3 A); [default cap adopted after SCF-05 calibration](../verification/scf.md#scf-05-calibration) |
| DIIS (M3 A) | [Pulay (1980)](../references/bibliography.md#pulay-1980), [Pulay (1982)](../references/bibliography.md#pulay-1982), [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest) | [M3 notes](../notes/scf/m3-scf-notes.md) | [Affine minimization](../derivations/scf/hartree-fock.md#diis) | [`DII-EQ-001`](../formulation/scf/hartree-fock.md#dii-eq-001)–[`DII-EQ-002`](../formulation/scf/hartree-fock.md#dii-eq-002) | [`verify_rhf.py`](../../tools/symbolic/verify_rhf.py) | [DIIS design](../design/scf.md#diis-proposed-numerical-test) | [`scf.cpp`](../../modules/scf/src/scf.cpp) | [Typed tests](../../modules/scf/tests/test_scf.cpp) | [Implementation record](../verification/scf.md#implementation-record), [length of the history](../verification/scf.md#diis-history) | Implemented (M3 A); [up to 30 pairs near the solution](#diis-history-provenance) in wide types since 2026-12-28 |
| UHF and spin diagnostic (M3 B) | [Pople and Nesbet (1954)](../references/bibliography.md#pople-nesbet-1954); independent spin-ladder derivation | [M3 notes](../notes/scf/m3-scf-notes.md) | [Spin variations](../derivations/scf/hartree-fock.md#uhf-independent-variations), [spin ladder](../derivations/scf/hartree-fock.md#total-spin-of-a-collinear-determinant) | [`UHF-EQ-001`](../formulation/scf/hartree-fock.md#uhf-eq-001)–[`UHF-EQ-004`](../formulation/scf/hartree-fock.md#uhf-eq-004) | [`verify_uhf.py`](../../tools/symbolic/verify_uhf.py) | [Iteration](../design/scf.md#iteration-and-final-orbitals), [restart](../design/scf.md#restart-proposed-field-choices) | [`scf.cpp`](../../modules/scf/src/scf.cpp), [`mahoqc-scf`](../../apps/common/scf_calculate.hpp) | [Typed tests](../../modules/scf/tests/test_scf.cpp), [executable tests](../../apps/scf/tests/test_mahoqc_scf.py), [independent oracle](../../tools/reference/scf-uhf-oracle.py) | [Implementation record and calibration](../verification/scf.md#implementation-record-part-b) | Implemented (M3 B) |
| ROHF (M3 C) | [Roothaan (1960)](../references/bibliography.md#roothaan-1960), Eq. (36) and Sec. 5 | [M3 notes](../notes/scf/m3-scf-notes.md) | [Single coupling operator](../derivations/scf/hartree-fock.md#rohf-high-spin-determinant-and-the-single-coupling-operator) | [`ROH-EQ-001`](../formulation/scf/hartree-fock.md#roh-eq-001)–[`ROH-EQ-002`](../formulation/scf/hartree-fock.md#roh-eq-002) | [`verify_rohf.py`](../../tools/symbolic/verify_rohf.py) | [Iteration](../design/scf.md#iteration-and-final-orbitals), [restart](../design/scf.md#restart-proposed-field-choices) | [`scf.cpp`](../../modules/scf/src/scf.cpp), [`mahoqc-scf`](../../apps/common/scf_calculate.hpp) | [Typed tests](../../modules/scf/tests/test_scf.cpp), [executable tests](../../apps/scf/tests/test_mahoqc_scf.py), [independent oracle](../../tools/reference/scf-uhf-oracle.py) | [Implementation record and calibration](../verification/scf.md#implementation-record-part-c) | Implemented (M3 C) |

The original M3 documentation-only contribution was AI-assisted using the
cited scientific literature and MahoQC documentation. It did not include
implementation or verification evidence; the later A–C contributions are
linked above. The acceptance-review follow-up was AI-assisted using MahoQC
formulation and tests. Its [verification record](../verification/scf.md#implementation-record-part-c)
links the Li and OH same-determinant check. No competing QC source was accessed.

## Molecular point groups (M4)

| Topic | Source references | Notes | Derivation | Normative equations | Symbolic verification | Design | Implementation | Tests | Verification | Status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| A: nuclear action and geometry | [M1](../formulation/system/molecular-system.md), Euclidean isometry; [Beruski and Vidal](../references/bibliography.md#beruski-vidal-2014) pp. 291–296 (comparison) | [Scope](../notes/symmetry/m4-symmetry-notes.md) | [Lift](../derivations/symmetry/point-groups.md#sym-eq-101) | [Group](../formulation/symmetry/point-groups.md#sym-eq-001), [projection](../formulation/symmetry/point-groups.md#sym-eq-002) | [Geometry identities](../../tools/symbolic/verify_symmetry.py) | [Detection and requests](../design/symmetry.md) | [Module](../../modules/symmetry/src/geometry.cpp), [requests](../../modules/symmetry/src/realize.cpp), [application](../../apps/symmetry/main.cpp) | [Independent oracle](../../tools/reference/symmetry.py), [executable](../../apps/symmetry/tests/geometry.py) | [Geometry](../verification/symmetry.md#implementation-record-part-a) | Part A implemented; defaults pending review |
| B: representations and adapted AOs | [M2](../formulation/basis/gaussian-basis.md), [Serre](../references/bibliography.md#serre-1977) pp. 13–24, 32–34, 106–109; [Dixon](../references/bibliography.md#dixon-1967) pp. 446–449; [Dupuis and King](../references/bibliography.md#dupuis-king-1977) pp. 615–616 | [Checks](../notes/symmetry/m4-symmetry-notes.md) | [Averaging](../derivations/symmetry/point-groups.md#sym-eq-103), [shells](../derivations/symmetry/point-groups.md#sym-eq-106), [linear](../derivations/symmetry/point-groups.md#sym-eq-108) | [Species](../formulation/symmetry/point-groups.md#sym-eq-003), [projectors](../formulation/symmetry/point-groups.md#sym-eq-007) | [Fourier identities](../../tools/reference/symmetry_ao.py) | [Computed species](../design/symmetry.md) | [Characters and models](../../modules/symmetry/src/species.cpp), [shells](../../modules/symmetry/src/shells.hpp), [adaptation](../../modules/symmetry/src/adapt.cpp), [application](../../apps/symmetry/catalogue.hpp) | [Typed tests](../../modules/symmetry/tests/test_species.cpp), [group](../../tools/reference/symmetry_species.py) and [AO](../../tools/reference/symmetry_ao.py) oracles | [Certificates](../verification/symmetry.md#implementation-record-part-b) | Part B implemented; gates under review |
| C: constrained determinants | [Dupuis and King](../references/bibliography.md#dupuis-king-1977) pp. 615–616, 618–621; [Serre](../references/bibliography.md#serre-1977) pp. 13–17; [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest), [Loos notation](../references/bibliography.md#loos-2026), [M3](../formulation/scf/hartree-fock.md) | [Scope of source checks](../notes/symmetry/m4-symmetry-notes.md) | [Covariance](../derivations/symmetry/point-groups.md#sym-eq-109) | [Blocks](../formulation/symmetry/point-groups.md#sym-eq-011), [counts](../formulation/symmetry/point-groups.md#sym-eq-012) | [Paired form](../derivations/symmetry/point-groups.md#sym-eq-110), analytic skew case | [SCF contract](../design/symmetry.md#c-scf-contract) | [Solver](../../modules/scf/src/scf.cpp), [blocks](../../modules/scf/src/blocked.hpp), [application](../../apps/common/scf_symmetry.hpp), [restart](../../apps/common/scf_symmetry_restart.hpp), [migration](../../tools/mahoqc_regression/migration.py) | [Typed](../../modules/scf/tests/test_scf.cpp), [executable](../../apps/scf/tests/symmetry.py), [migration](../../tests/test_regression_tools.py) | [Part C evidence](../verification/symmetry.md#implementation-record-part-c) | Implemented; [part D evidence](../verification/symmetry.md#implementation-record-part-d) recorded |

2026-12-12: AI-assisted documentation only. Original derivations from the
listed inputs and owner decisions; no competing source accessed or prior
relevant exposure known to the drafting agent. No imported tables. Initial paper review was pending;
[follow-up](../notes/symmetry/m4-symmetry-notes.md) on 2026-12-12 records the
new sources, geometry counterexamples and owner decisions. AI-assisted
revision, no competing source used. Part A implementation on 2026-12-12 was
AI-assisted from the approved MahoQC documents and owner/judge decisions;
no other QC source or validation program used, no known relevant prior
exposure. The implementation agent did not repeat the literature review.
No change to the SCF schema or implementation in this part.
The AI-assisted review fixes follow the same source policy and owner/judge
instructions. See [bounds and direct fits](../derivations/symmetry/point-groups.md#bounds-and-direct-fits-for-part-a),
[orientation](../../modules/symmetry/src/orientation.hpp), [site checks](../../modules/symmetry/src/sites.hpp),
[subgroups](../../modules/symmetry/src/subgroup.hpp), [composition and arithmetic tests](../../modules/symmetry/tests/test_geometry.cpp)
and the [holdout record](../verification/symmetry.md#geometry-review-holdouts).
Round 2 (2026-12-13 JST): the same AI-assisted process used MahoQC review
counterexamples and judge decisions for [embedding checks](../../modules/symmetry/src/embedding.hpp),
[competition](../../modules/symmetry/src/competition.hpp), residual and template fits.
The [symbolic pair identity](../../tools/symbolic/verify_symmetry.py) and
[requested orbit checks](../../tools/reference/symmetry.py) use the existing
fixed-action specification, not external QC outputs.
Round 3 (2026-12-13 JST), also AI-assisted: judge decision on ordinary
detection precedence, [kernel and orbit argument](../derivations/symmetry/point-groups.md#bounds-and-direct-fits-for-part-a),
[implementation](../../modules/symmetry/src/realize.cpp) and
[containment and forced-fit checks](../verification/symmetry.md#requested-action-review-round-3).
Round 4, AI-assisted from the same specification and review process:
[direct mirror frame](../derivations/symmetry/point-groups.md#bounds-and-direct-fits-for-part-a),
[measured direction costs](../../modules/symmetry/src/realize.cpp) and
[thin triple checks](../verification/symmetry.md#requested-action-review-round-4).
No other QC implementation was used and no relevant prior exposure is known.

Part B (2026-12-13 JST) was AI-assisted from the MahoQC formulation,
derivation, prior source review and owner decisions. No competing QC source,
external validation program, character table or known relevant prior exposure.
The implementation agent did not repeat the literature review. Dixon is
limited to the class-algebra discussion on pp. 446–447 (1)–(2). The AO
checks read the repository's neutral [basis data](../../modules/basis/data/bse/sto-3g.json).
The [overlap-only path](../../modules/integrals/src/mcmurchie_davidson.hpp)
and [public reduction](../../modules/scf/src/scf.cpp) reuse M2 and M3;
no SCF symmetry integration or migration is claimed.
Part B review round 1, also AI-assisted: MahoQC review counterexamples and
judge decisions led to the [same-span frame correction and handover](../design/symmetry.md#clarified-in-implementation-m4-part-b),
[block QR](../../modules/symmetry/src/shells.hpp), catalogue checks and
[holdouts](../verification/symmetry.md#part-b-review-holdouts). The numerical
correction targets the existing [retained metric](../formulation/symmetry/point-groups.md#sym-eq-009);
no change to the M3 reduction, no external QC source or validator.

Part C (2026-12-13 JST) was AI-assisted from the MahoQC equations, prior
source review, design and owner decisions. No competing QC implementation,
external validator or known relevant prior exposure. No implementation was
copied or translated; no new literature consultation is claimed. M3 physical
contractions and independent determinant tests are reused. The common schema
migration changes no scientific reference number. Part C review round 1
isolated accumulation error in the [AO sums](../formulation/scf/hartree-fock.md#scf-eq-001)
before the [retained projection](../formulation/scf/hartree-fock.md#scf-eq-002).
The [holdouts](../verification/symmetry.md#part-c-review-holdouts) cover
symmetry-only compensated summation and provider isometry. AI-assisted
from the same sources and internal review; no gate or equation change.

## Gradients, geometry optimization and frequencies (M5)

| Topic | Source references | Notes | Derivation | Normative equations | Symbolic verification | Design | Implementation | Tests | Verification | Status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| A: derivative integrals and nuclear repulsion gradient | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest) Eqs. (9.2.5), (9.3.4), (9.3.14), (9.4.5), (9.9.1)–(9.9.10) (comparison); [M2](../formulation/integrals/molecular-integrals.md); [M1](../formulation/system/molecular-system.md) (GEO-EQ-004) | [M5 notes](../notes/gradients/m5-gradients-notes.md) | [`DRV-EQ-101`](../derivations/gradients/derivative-integrals.md#drv-eq-101)–[`DRV-EQ-108`](../derivations/gradients/derivative-integrals.md#drv-eq-108) | [`DRV-EQ-001`](../formulation/gradients/derivative-integrals.md#drv-eq-001)–[`DRV-EQ-008`](../formulation/gradients/derivative-integrals.md#drv-eq-008), [`GRD-EQ-001`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-001) | [`verify_derivative_integrals.py`](../../tools/symbolic/verify_derivative_integrals.py) (DRV-TR-001 to DRV-TR-003) | [Part A](../design/gradients.md#derivative-integrals), [clarified in implementation](../design/gradients.md#part-a-clarifications) | [`integrals.hpp`](../../modules/integrals/include/mahoqc/integrals/integrals.hpp), [`derivatives.hpp`](../../modules/integrals/src/derivatives.hpp), [`molecule.hpp`](../../modules/system/include/mahoqc/system/molecule.hpp) (`nuclear_repulsion_gradient`) | [`test_derivatives.cpp`](../../modules/integrals/tests/test_derivatives.cpp), [`test_nuclear_gradient.cpp`](../../modules/system/tests/test_nuclear_gradient.cpp); references [`derivative-integrals-test-values.py`](../../tools/reference/derivative-integrals-test-values.py) (finite differences of oracle 3, bounds from [`integral_bounds.py`](../../tools/reference/integral_bounds.py)), [`nuclear-gradient-test-values.py`](../../tools/reference/nuclear-gradient-test-values.py) | [Record](../verification/gradients.md#part-a-implementation-record) | Implemented and symbolically verified (M5 part A, 2026-12-13); [AI second reading](../verification/gradients.md#source-fidelity) |
| B: HF gradients and energy-weighted density | [Pulay (1969)](../references/bibliography.md#pulay-1969) pp. 197–202; [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest) Secs. 4.2.6–4.2.7; [M3](../formulation/scf/hartree-fock.md), [M4](../formulation/symmetry/point-groups.md) | [M5 notes](../notes/gradients/m5-gradients-notes.md) | [`GRD-EQ-101`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-101)–[`GRD-EQ-112`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-112) | [`GRD-EQ-001`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-001)–[`GRD-EQ-007`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-007) | [`verify_hf_gradient.py`](../../tools/symbolic/verify_hf_gradient.py) (GRD-TR-001 to GRD-TR-004, including the closed-form whole-gradient models) | [Part B](../design/gradients.md#gradient), [clarified in implementation](../design/gradients.md#part-b-clarifications) | [`scf_gradient.hpp`](../../modules/scf_gradient/include/mahoqc/scf_gradient/scf_gradient.hpp), [`scf_gradient.cpp`](../../modules/scf_gradient/src/scf_gradient.cpp), [`scf.hpp`](../../modules/scf/include/mahoqc/scf/scf.hpp) (`spin_fock`, `dropped`), [`mahoqc-scf-gradient`](../../apps/scf_gradient/main.cpp) | [`test_scf_gradient.cpp`](../../modules/scf_gradient/tests/test_scf_gradient.cpp), [`test_mahoqc_scf_gradient.py`](../../apps/scf_gradient/tests/test_mahoqc_scf_gradient.py); references [`scf-gradient-test-values.py`](../../tools/reference/scf-gradient-test-values.py) (energy differences at 512 bits, paired H2 oracle) | [Record](../verification/gradients.md#part-b-implementation-record) | Implemented and symbolically verified (M5 part B, 2026-12-14); [AI second reading and limits](../verification/gradients.md#source-fidelity) |
| C: geometry optimization | [Fletcher (1970)](../references/bibliography.md#fletcher-1970) Eq. (6); [Schlegel (1982)](../references/bibliography.md#schlegel-1982) p. 216 (four measures, not inclusive bounds); [Pulay (1969)](../references/bibliography.md#pulay-1969) Sec. 5 | [M5 notes](../notes/gradients/m5-gradients-notes.md) | [`OPT-EQ-101`](../derivations/gradients/geometry-optimization.md#opt-eq-101)–[`OPT-EQ-106`](../derivations/gradients/geometry-optimization.md#opt-eq-106) | [`OPT-EQ-001`](../formulation/gradients/geometry-optimization.md#opt-eq-001)–[`OPT-EQ-006`](../formulation/gradients/geometry-optimization.md#opt-eq-006) | [`verify_optimization.py`](../../tools/symbolic/verify_optimization.py) (OPT-TR-001 to OPT-TR-005) | [Provider interfaces](../design/gradients.md#provider), [rigid-motion vectors](../design/gradients.md#rigid-motion-vectors), [optimizer](../design/gradients.md#optimizer) (`optimization`), [clarified in implementation](../design/gradients.md#part-c-clarifications) | [`rigid_motion.hpp`](../../modules/system/include/mahoqc/system/rigid_motion.hpp), [`optimization.hpp`](../../modules/optimization/include/mahoqc/optimization/optimization.hpp), [`optimization.cpp`](../../modules/optimization/src/optimization.cpp), [`optimization_provider.hpp`](../../modules/scf_gradient/include/mahoqc/scf_gradient/optimization_provider.hpp), [`optimization_provider.cpp`](../../modules/scf_gradient/src/optimization_provider.cpp), [`mahoqc-optimize`](../../apps/optimize/main.cpp) | [`test_rigid_motion.cpp`](../../modules/system/tests/test_rigid_motion.cpp), [`test_optimization.cpp`](../../modules/optimization/tests/test_optimization.cpp), [`test_optimization_provider.cpp`](../../modules/scf_gradient/tests/test_optimization_provider.cpp), [`test_mahoqc_optimize.py`](../../apps/optimize/tests/test_mahoqc_optimize.py); references [`optimization-test-values.py`](../../tools/reference/optimization-test-values.py) (paired H2 oracle bond length), calibration [`optimization-energy-noise.py`](../../tools/reference/optimization-energy-noise.py) | [Record](../verification/gradients.md#part-c-implementation-record) | Implemented and symbolically verified (M5 part C, 2026-12-14); [AI second reading](../verification/gradients.md#source-fidelity) |
| D: harmonic frequencies and masses | [Pulay (1969)](../references/bibliography.md#pulay-1969) pp. 197–198; [CODATA 2022](../references/bibliography.md#codata-2022) (existing factors); data sources [Wang et al. (2021)](../references/bibliography.md#wang-2021), [Meija et al. (2016)](../references/bibliography.md#meija-2016) (representative abundances; M5 defines the selection rule) | [M5 notes](../notes/gradients/m5-gradients-notes.md) | [`FRQ-EQ-101`](../derivations/gradients/harmonic-frequencies.md#frq-eq-101)–[`FRQ-EQ-107`](../derivations/gradients/harmonic-frequencies.md#frq-eq-107) | [`FRQ-EQ-001`](../formulation/gradients/harmonic-frequencies.md#frq-eq-001)–[`FRQ-EQ-005`](../formulation/gradients/harmonic-frequencies.md#frq-eq-005) | [Symbolic checks](../../tools/symbolic/verify_frequencies.py) | [Provider interfaces](../design/gradients.md#provider), [rigid-motion vectors](../design/gradients.md#rigid-motion-vectors), [part D](../design/gradients.md#hessian-and-frequencies) (`frequencies`), [isotope data](../design/gradients.md#isotope-mass-data) | [Driver](../../apps/frequencies/frequencies.hpp), [HF adapter](../../modules/scf_gradient/include/mahoqc/scf_gradient/frequencies_provider.hpp), [analysis](../../modules/frequencies/src/frequencies.cpp), [masses](../../modules/system/include/mahoqc/system/isotopes.hpp) | [Typed tests](../../modules/frequencies/tests/test_frequencies.cpp), [executable](../../apps/frequencies/tests/test_frequencies.py), [data checker](../../tools/check-isotope-data.py) | [Record](../verification/gradients.md#part-d-implementation-record) | Part D; isotope data not human-checked |

2026-12-13: AI-assisted documentation only, from the MahoQC M1–M4
documents, the owner decisions of 2026-12-11 and the pages of the sources
listed in the [M5 notes](../notes/gradients/m5-gradients-notes.md#sources-consulted).
The derivations were written independently; no competing QC source code or
documentation of another program's internals was accessed, no tables or
pseudocode were copied, and no relevant prior exposure is known to the
drafting agent. The Crossref records of the five new references were
re-checked on 2026-12-13.
The owner decisions of 2026-12-13 (D1–D8,
[design](../design/gradients.md#owner-decisions-of-2026-12-13)) were applied
to the documents the same day; they change module placement, scope and
data policy, and no equation. The module split of D2 (two modules
`optimization` and `frequencies`, replacing the single combined module
recorded earlier that day) and the judge decisions J1 and J2 of 2026-12-13
([design](../design/gradients.md#judge-decisions-of-2026-12-13)) were
applied the same day; they change interfaces and module content, and no
equation.

2026-12-13, M5 part A: AI-assisted implementation of the derivative kernels
in `integrals` and the nuclear repulsion gradient in `system`, from the
MahoQC M1–M5 documents only. No competing quantum chemistry source code,
library or documentation of another program's internals was consulted. The
oracle is new driver code over the existing M2 oracle 3 and bound
evaluator; the design points left open were resolved in
[`gradients.md`](../design/gradients.md#part-a-clarifications) without a
change of any equation.

2026-12-14, M5 part B: AI-assisted implementation of the Hartree–Fock
gradients in the new module `scf_gradient`, the public spin-Fock builder and
the dropped overlap eigenvectors in `scf`, and `mahoqc-scf-gradient`, from the
MahoQC M1–M5 documents only. No competing quantum chemistry source code,
library or documentation of another program's internals was consulted. The
oracles are MahoQC's own SCF energies differenced at 512 bits and a new
paired-determinant energy of H2 over the M2 integrals; the design points
left open were resolved in
[`gradients.md`](../design/gradients.md#part-b-clarifications) without a
change of any equation. Fix round of the part B review (same day, same
sources): open-shell truncated tests, the closed-form symbolic check
`GRD-TR-004`, references regenerated at the step $h=10^{-12}$ bohr, the
torque gate revised (B6), the gap diagnostics written, and the SCF driver
shared in `apps/common/` (B13); `mahoqc-scf` behaviour unchanged.

2026-12-14, M5 part C: AI-assisted implementation of the rigid-motion
vectors in `system`, the new module `optimization` (trust-region BFGS in
Cartesian coordinates with its provider interface), the Hartree–Fock adapter
and the symmetry constraint in `scf_gradient`, the owned optional sections of
the `io` reader, and `mahoqc-optimize`, from the MahoQC M1–M5 documents only.
No competing quantum chemistry source code, library or documentation of
another program's internals was consulted, and no other program was run. The
oracles are closed-form synthetic surfaces, the paired-determinant energy of
H2 over the M2 integrals, MahoQC's own verified gradient and energy
executables, and an exact SymPy check of the update and step formulas. The
design points left open were resolved in
[`gradients.md`](../design/gradients.md#part-c-clarifications) without a
change of any equation. The energy resolution is
$16e\max(1,\lvert E_1\rvert+\lvert E_2\rvert+E_{\mathrm{nuc}})$ by owner
decision of 2026-12-14 (review C-01, C18), supplied through the provider's
energy scale and calibrated by the empirical printed-energy proxy of
[`optimization-energy-noise.py`](../../tools/reference/optimization-energy-noise.py)
on STO-3G and 6-31G lines.

2026-12-15, part C second review: judge option A supersedes owner option D
of 2026-12-14 ([C19](../design/gradients.md#c19)). Removed the experimental
step-span count and warning: full numerical span missed about 0.52 bohr
soft bond error on the binary32 triangle. Mixed steps need not establish
accurate curvature. No convergence or numerical rule changed. Clarified
C18 (owner option (b)) and extended the harmonic test to distinguish
refreshing the accepted scale from freezing it at the start
([record](../verification/gradients.md#part-c-implementation-record)).
AI assistance: Pi openai/gpt-6.3-astra, from MahoQC materials and review
directions only; no competing QC source or library used, no implementation
copied or translated, no known relevant prior source exposure.

2026-12-15, M5 part D: Pi openai/gpt-6.3-astra, from the MahoQC equations,
provider design, verification plan and owner-supplied independent tool
transcriptions ([record](../../modules/system/data/isotopes/most-abundant-isotopes.provenance.json)).
No competing QC implementation, internal documentation or library consulted,
no external implementation copied or translated, no relevant prior exposure
known to this agent. The two transcriptions use a common text layer and
are not a second human reading. The owner does not require one. Separate
AI image checks are detailed in the [verification record](../verification/gradients.md#part-d-implementation-record).

Part D follow-up, same date and AI model: clarified assumptions in the
harmonic derivation and formulation for scientific re-review (no formula
change), implemented the [resolution screen](../../modules/frequencies/src/frequencies.cpp),
[displaced rank distinction](../../modules/scf/src/scf.cpp) and [case echo](../../tools/mahoqc_regression/tree.py).
See [boundary tests](../../apps/frequencies/tests/test_boundaries.py) and
[harness tests](../../apps/frequencies/tests/test_harness.py). No competing
QC implementation consulted, no known relevant prior exposure or external validation.

2026-12-16: Pi openai/gpt-6.3-astra completed the [AI second reading](../verification/gradients.md#source-fidelity)
against rendered page images. The review clarified Pulay's force sign,
Meija's Column 9 citation and the limits of the Schlegel and Wang passages.
It covered isotope column meanings, not values. No equation or data changed.

2026-12-16, M5 part E: Pi openai/gpt-6.3-astra assisted with the
[regressions](../../regressions/M000005/README.md), [samples](../verification/gradients.md#samples),
[case expansion](../../tools/mahoqc_regression/tree.py), [geometry comparisons](../../tools/mahoqc_regression/quantities.py),
[harness tests](../../tests/test_regression_tools.py), [open-shell slopes](../../tools/reference/scf-uhf-oracle.py),
manual and [verification](../verification/gradients.md#part-e). The new
references use producer `de5cb5b`. No formulation or production change.
MahoQC materials and the published force-difference basis of Pulay (1969)
were used. No known prior source exposure; no competing implementation
consulted, copied or translated. The public interfaces below were used
only to request observable numerical results.

For the [part E review checks](../verification/gradients.md#part-e-review-checks),
Pi openai/gpt-6.3-astra assisted with stored-reference validation, direct
geometry comparison, manual key discovery, tests and documentation using
MahoQC materials. No known relevant prior source exposure; no other QC
implementation consulted or run for these fixes. The producer, reference
files and scientific scope are unchanged.

## Input and output follow-up (2026-12-15)

Pi (openai/gpt-6.3-astra) assisted with the [schema](../design/input-output-schema.md),
[reader](../../modules/io/src/input.cpp), executable diagnostics,
[verification](../verification/io.md), manual and CI timeout change. The
65536-bit input cap, uniform output directory errors and 120-minute `full`
job budget follow the owner decisions of 2026-12-14. No equations changed.
Only MahoQC and general software interfaces were used, not another quantum
chemistry implementation or library.

## Version text (2026-12-24)

The [version text](../design/input-output-schema.md#version-text) of the outputs, its
[script](../../cmake/source_revision.cmake), [tests](../../tests/test_source_revision.py) and
[verification](../verification/io.md#version-text) follow the owner decision of 2026-12-24. AI-assisted: implementation, review and fixes by Pi, Claude Opus 5.6 (separate sessions),
judgement by Pi, GPT-6.3 Astra, from that decision and general CMake and Git documentation. No equation or number changes. No other quantum chemistry program's source
code was read, and no relevant prior exposure was identified in this work.

## Conventional MP2 (M6)

| Topic | Source references | Notes | Derivation | Normative equations | Symbolic verification | Design | Implementation | Tests | Verification | Status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| A: four-index transformation | [Loos](../references/bibliography.md#loos-2026) (1.378)–(1.384); [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest) pp. 764, 766; [Pople et al.](../references/bibliography.md#pople-binkley-seeger-1976) §5 (cost context) | [M6](../notes/mp2/m6-mp2-notes.md) | [`MP2-EQ-109`](../derivations/mp2/mp2.md#mp2-eq-109) | [`MP2-EQ-002`](../formulation/mp2/mp2.md#mp2-eq-002) | [MP2-TR-003](../../tools/symbolic/verify_mp2.py) | [Fused contractions and batches](../design/mp2.md) | [Blocks](../../modules/posthf/src/transform.hpp), [quarters](../../modules/posthf/src/transform.cpp), [plan fields](../../modules/posthf/include/mahoqc/posthf/mp2.hpp) | [Direct AO oracle and payload checks](../../modules/posthf/tests/test_transform.cpp) | [Part A](../verification/mp2.md#part-a-results) | Rectangular path for review |
| B: full-group selection | [M4 actions](../formulation/symmetry/point-groups.md) and independent derivation | [M6](../notes/mp2/m6-mp2-notes.md) | [`MP2-EQ-110`](../derivations/mp2/mp2.md#mp2-eq-110)–[`MP2-EQ-111`](../derivations/mp2/mp2.md#mp2-eq-111) | [`MP2-EQ-008`](../formulation/mp2/mp2.md#mp2-eq-008) | [MP2-TR-004](../../tools/symbolic/verify_mp2.py) | [Partner blocks](../design/mp2.md) | [Descriptors](../../modules/symmetry/include/mahoqc/symmetry/species.hpp), [adaptation](../../modules/symmetry/src/adapt.cpp), [ranks](../../modules/posthf/src/rank.hpp), [slices](../../modules/posthf/src/slices.cpp), [tree](../../modules/posthf/src/stream.cpp), [tuples](../../modules/posthf/src/stream.hpp) | [Handover](../../modules/symmetry/tests/test_species.cpp), [dense and prefix checks](../../modules/posthf/tests/test_blocks.cpp) | [Part B](../verification/mp2.md#part-b-results) | AI-assisted, for review |
| C: RHF and UHF spin energies, freeze and additivity | [Møller and Plesset](../references/bibliography.md#moller-plesset-1934) (13)–(16), (29), (39)–(40) (later comparison only); [Binkley and Pople](../references/bibliography.md#binkley-pople-1975) (1)–(4); [Pople et al.](../references/bibliography.md#pople-binkley-seeger-1976) (2)–(12), (14), §6; [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest) (14.1.21), (14.2.53); [Loos](../references/bibliography.md#loos-2026) (1.367)–(1.375); [M3](../formulation/scf/hartree-fock.md) | [M6](../notes/mp2/m6-mp2-notes.md) | [`MP2-EQ-101`](../derivations/mp2/mp2.md#mp2-eq-101)–[`MP2-EQ-108`](../derivations/mp2/mp2.md#mp2-eq-108), [`MP2-EQ-112`](../derivations/mp2/mp2.md#mp2-eq-112) | [`MP2-EQ-001`](../formulation/mp2/mp2.md#mp2-eq-001)–[`MP2-EQ-007`](../formulation/mp2/mp2.md#mp2-eq-007) | [MP2-TR-001 and MP2-TR-002](../../tools/symbolic/verify_mp2.py) | [Reference checks and reduction](../design/mp2.md#gates) | [API](../../modules/posthf/include/mahoqc/posthf/mp2.hpp), [reference and sum](../../modules/posthf/src/energy.cpp), [term](../../modules/posthf/src/energy.hpp) | [Exact oracle](../../tools/reference/mp2-test-values.py), [typed energies](../../modules/posthf/tests/test_energy.cpp), [fresh solves and direct AO](../../apps/scf/tests/mp2_reference.cpp) | [Part C](../verification/mp2.md#part-c-results) | AI-assisted, for review; [external results](../verification/mp2.md#external-mp2) separate |
| D: fresh HF and MP2 output | Same sources as C | [Interface choices](../notes/mp2/m6-mp2-notes.md#proposals) | [`MP2-EQ-106`](../derivations/mp2/mp2.md#mp2-eq-106) | [`MP2-EQ-007`](../formulation/mp2/mp2.md#mp2-eq-007) | No new mathematics | [Executable contract](../design/mp2.md#executable-contract-owner) | [Application](../../apps/mp2/main.cpp), [SCF driver](../../apps/common/scf_calculate.hpp), [IO](../../modules/io/src/input.cpp), [echo](../../tools/mahoqc_regression/tree.py) | [Contract and replay](../../apps/mp2/tests/test_mp2.py) | [Part D](../verification/mp2.md#part-d-results) | [Manual](../manual/mahoqc-mp2.md); for review |
| E: conventional MP2 regression coverage | Same sources as C | [Scope](../notes/mp2/m6-mp2-notes.md#scope) | [Spin reduction](../derivations/mp2/mp2.md#mp2-eq-107) | [`MP2-EQ-004`](../formulation/mp2/mp2.md#mp2-eq-004)–[`MP2-EQ-008`](../formulation/mp2/mp2.md#mp2-eq-008) | No new mathematics | [Self references](../design/regression-harness.md#self-reference) | [Unchanged producer](../../apps/mp2/main.cpp), [runner](../../tools/run-regression.py), [discrete fields](../../tools/mahoqc_regression/symmetry_checks.py), [sample reader](../../modules/io/tests/check_input.cpp) | [Cases](../../regressions/M000006/README.md), [samples](../../samples/M000006/README.md), [runner field checks](../../apps/mp2/tests/test_regression_fields.py) | [Part E](../verification/mp2.md#part-e) | For review; self references are change detectors only |

2026-12-17: AI-assisted documentation only. Based on the listed readings,
MahoQC equations and owner requirements. No external QC implementation was
consulted or translated; no relevant source exposure identified in this work.
At first drafting all three primary papers had metadata only. The
[AI second reading](../notes/mp2/m6-mp2-notes.md#second-reading) checked
the two UHF papers, MEST and Loos, separately from prior reviewer and
Crossref checks. At that date the 1934 paper was still metadata only. The fused schedule and validation gates are MahoQC
design, not source claims. The [three policy choices](../notes/mp2/m6-mp2-notes.md#proposals)
were approved on 2026-12-17.

Part A: AI-assisted implementation and tests from the MahoQC documents
above, without a new literature reading. No other QC implementation used,
copied or translated; no relevant source exposure identified in this work.
Evidence covers the rectangular kernel, not symmetry, energies or external validation;
[O2 probe disagreement](../verification/mp2.md#oxygen-resolution) unresolved at part A, not a reference.

Part B review: AI-assisted [coefficient range checks](../../modules/posthf/src/slices.cpp)
and [handover, rank and stream tests](../../modules/posthf/tests/test_blocks.cpp)
from the existing M4 and M6 records and reviewer probes. See the
[review evidence](../verification/mp2.md#part-b-review-results). The archive
comparison is against earlier MahoQC programs, not an external validator.
No new literature reading, equation change, outside QC implementation use,
copying, translation or relevant prior source exposure identified.

Part C: AI-assisted library, tests and numerical checks from the existing
MahoQC M3/M4 and M6 equations and design. The earlier MahoQC-only probe
suggests a [precision mix](../verification/mp2.md#oxygen-resolution) but
does not establish the original precisions or supply an energy oracle. No external QC program was run or used as an implementation source;
no copying, translation or relevant prior source exposure identified. No
new source reading or change in formulation. The 1934 source hold remained at part C.

Part C review: AI-assisted [supplementary plan](../verification/mp2.md#c-confirmation),
[typed checks](../../modules/posthf/tests/test_energy.cpp), [rational audit](../../tools/reference/mp2-test-values.py)
and [results](../verification/mp2.md#c-review-results) from the above equations,
MahoQC code, independent arithmetic and review requirements. No production or
formulation change, new source reading, external QC use, copying, translation
or relevant prior source exposure identified. Historical counts are distinct
from prospective confirmation; the original source hold was unchanged at that review.

Part D: AI-assisted application, tests and documentation from MahoQC's
existing SCF and MP2 contracts and the owner requirements. No new literature
reading or mathematics. No other QC program run, consulted, copied or
translated; no relevant prior source exposure identified. The 1934 source
hold and part E comparisons remained open at part D.

Part E (2026-12-19): Pi openai/gpt-6.3-astra assisted with cases, samples,
test infrastructure, the offline validator, measurements and manual review.
Inputs came from the M6 plan and existing MahoQC geometries, occupations,
basis and equations. No new mathematics or literature reading by the implementation agent. No known
relevant prior source exposure, external implementation inspection, copying
or translation. PySCF use was restricted to the public interface for the
separate numerical checks below.

Part E review fixes (2026-12-19): Pi openai/gpt-6.3-astra added the
[runner test](../../apps/mp2/tests/test_regression_fields.py) and checked
[one-field mismatches and omissions](../verification/mp2.md#e-review-results)
using MahoQC materials and review instructions. The agent integrated the
separate reading below without consulting the paper or running an external
validator. No known relevant prior source exposure or use, copying or
translation of another QC implementation. No producer or reference changes.

Separate source review (2026-12-19): an independent AI second reader
(Pi openai/gpt-6.3-astra) checked the 1934 page images against M6, not
another QC implementation. The [reading record](../notes/mp2/m6-mp2-notes.md#mp1934-reading)
and [qualified result](../verification/mp2.md#source-fidelity) supersede
the historical hold. This is a later cross-check of the partition and
doubles result, not a source for the spatial spin reductions, a human
approval or a change to the equations.

<a id="m6-range-provenance"></a>
Range rule (2026-12-27): by owner decision a product lost to underflow counts as zero.
Pi, Claude Opus 5.6 derived the [bounds](../design/mp2.md#lost-products) from the rounding
model of the [scalar types](../design/scalar-types.md), the [gates](../design/mp2.md#gates)
and the orthonormality of the orbitals, and wrote code, tests and the
[record](../verification/mp2.md#m6-range). No equation of the formulation and no gate changed. No literature
was read, no other QC program was run or consulted, nothing was copied or translated;
no relevant prior source exposure identified. Pi, GPT 6.3 Astra derived the bounds
independently and found them to hold; Pi, Claude Opus 5.6 judged the review in another
session and corrected their stated conditions.
No human has checked the bounds.

## Configuration interaction (M7)

| Topic | Source references | Notes | Derivation | Normative equations | Symbolic verification | Design | Implementation | Tests | Verification | Status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Determinants, strings, phases and matrix elements | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest) (1.2.1)–(1.2.29), (1.4.2)–(1.4.42), (11.6.1)–(11.6.3), (11.7.1)–(11.7.2), (11.8.7)–(11.8.32); [Loos](../references/bibliography.md#loos-2026) (1.204)–(1.231); for comparison (AI second reading, 2026-12-19): [Slater (1929)](../references/bibliography.md#slater-1929) pp. 1305–1307, 1310; [Condon (1930)](../references/bibliography.md#condon-1930) pp. 1129–1131; [Knowles and Handy (1984)](../references/bibliography.md#knowles-handy-1984) pp. 316–318; [Olsen et al. (1988)](../references/bibliography.md#olsen-1988) (6), (9a)–(9c), (27)–(29) | [M7](../notes/ci/m7-ci-notes.md) | [`DET-EQ-101`](../derivations/ci/ci.md#det-eq-101)–[`DET-EQ-106`](../derivations/ci/ci.md#det-eq-106) | [`DET-EQ-001`](../formulation/ci/ci.md#det-eq-001)–[`DET-EQ-004`](../formulation/ci/ci.md#det-eq-004), [`CI-EQ-003`](../formulation/ci/ci.md#ci-eq-003) | [DET-TR-001 to DET-TR-003](../../tools/symbolic/verify_ci.py) | [Data types and action](../design/ci.md#hamiltonian-action), [part A clarifications](../design/ci.md#clarified-in-implementation-m7-part-a) | Part A: [strings, ranks and replacement tables](../../modules/ci/src/strings.cpp) ([header](../../modules/ci/include/mahoqc/ci/strings.hpp)) | [typed checks](../../modules/ci/tests/test_spaces.cpp), [verifier](../../tools/reference/ci-oracle.py) | [Part A results](../verification/ci.md#part-a-results), [plan](../verification/ci.md) | Part A (strings, ranks, replacement phases) implemented and verified 2026-12-19; [matrix elements and action](#ci-part-b) implemented in part B |
| Spin operators, spin completeness, counts, projector and joint cluster resolution | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest) (2.2.28)–(2.2.38), (2.4.1)–(2.4.40), (11.8.59)–(11.8.65); for comparison (AI second reading, 2026-12-19): [Löwdin (1955)](../references/bibliography.md#lowdin-1955) (3)–(7); [Olsen et al. (1988)](../references/bibliography.md#olsen-1988) (10)–(13); [Roos (1972)](../references/bibliography.md#roos-1972) (4) | [M7](../notes/ci/m7-ci-notes.md) | [`SPN-EQ-101`](../derivations/ci/ci.md#spn-eq-101)–[`SPN-EQ-106`](../derivations/ci/ci.md#spn-eq-106), [`CI-EQ-111`](../derivations/ci/ci.md#ci-eq-111) | [`SPN-EQ-001`](../formulation/ci/ci.md#spn-eq-001)–[`SPN-EQ-004`](../formulation/ci/ci.md#spn-eq-004), [`CI-EQ-006`](../formulation/ci/ci.md#ci-eq-006) | [SPN-TR-001 to SPN-TR-003, CI-TR-006](../../tools/symbolic/verify_ci.py) | [Eigensolvers](../design/ci.md#eigensolvers), [part A clarifications](../design/ci.md#clarified-in-implementation-m7-part-a) | Part A: [counts](../../modules/ci/src/space.cpp), [spin operator and projector](../../modules/ci/src/spin.cpp) ([header](../../modules/ci/include/mahoqc/ci/spin.hpp)) | [typed checks](../../modules/ci/tests/test_spaces.cpp), [verifier](../../tools/reference/ci-oracle.py) | [Part A results](../verification/ci.md#part-a-results), [plan](../verification/ci.md) | Part A (counts, $\hat{\mathcal S}^2$, projector, spin expectation) implemented and verified 2026-12-19; [cluster resolution in part C](#ci-part-c) |
| Inactive folding, class sectors and the CIS, CISD, CASCI and full-CI models | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest) (10.2.15)–(10.2.22), (10.8.25)–(10.8.29), section 11.1.3, (11.2.1)–(11.3.21), (12.5.12), (12.5.16); [Roothaan (1960)](../references/bibliography.md#roothaan-1960) (4)–(5), (16), (21); [Loos](../references/bibliography.md#loos-2026) (1.233)–(1.236); [Knowles and Handy (1989)](../references/bibliography.md#knowles-1989) p. 81 (core Fock example, not scalar decomposition); for comparison (AI second reading, 2026-12-19): [Roos et al. (1980)](../references/bibliography.md#roos-taylor-siegbahn-1980) pp. 158–161, (21a); [Olsen et al. (1988)](../references/bibliography.md#olsen-1988) RAS, pp. 2185, 2189; [Foresman et al. (1992)](../references/bibliography.md#foresman-1992) (2.13)–(2.14); [Maurice and Head-Gordon (1995)](../references/bibliography.md#maurice-head-gordon-1995) pp. 363–364, (4), (11), whose ROHF CIS is smaller than the class-sector space and is not its source; [Roos (1972)](../references/bibliography.md#roos-1972) (24) | [M7](../notes/ci/m7-ci-notes.md) | [`CI-EQ-101`](../derivations/ci/ci.md#ci-eq-101)–[`CI-EQ-107`](../derivations/ci/ci.md#ci-eq-107), [`CI-EQ-109`](../derivations/ci/ci.md#ci-eq-109), [`CI-EQ-110`](../derivations/ci/ci.md#ci-eq-110) | [`CI-EQ-001`](../formulation/ci/ci.md#ci-eq-001), [`CI-EQ-002`](../formulation/ci/ci.md#ci-eq-002), [`CI-EQ-004`](../formulation/ci/ci.md#ci-eq-004) (ROHF CIS rule of the owner decision on the review), [`CI-EQ-005`](../formulation/ci/ci.md#ci-eq-005) | [CI-TR-001 to CI-TR-005](../../tools/symbolic/verify_ci.py) | [Orbital selection](../design/ci.md#orbital-selection), [part A clarifications](../design/ci.md#clarified-in-implementation-m7-part-a) | Part A: [class keys](../../modules/ci/src/strings.cpp), [sector blocks](../../modules/ci/src/space.cpp) ([header](../../modules/ci/include/mahoqc/ci/space.hpp)) | [typed checks](../../modules/ci/tests/test_spaces.cpp), [verifier](../../tools/reference/ci-oracle.py) | [Part A results](../verification/ci.md#part-a-results), [plan](../verification/ci.md) | Part A (sector spaces of the four models, ROHF content of CI-EQ-110, RHF reduction) implemented and verified 2026-12-19; [inactive folding](#ci-part-b) implemented in part B |
| Abelian blocking from the M4 working group | [M4 subgroup rule](../design/symmetry.md#selecting-a-subgroup) and independent derivation | [M7](../notes/ci/m7-ci-notes.md) | [`DET-EQ-107`](../derivations/ci/ci.md#det-eq-107) | [`DET-EQ-005`](../formulation/ci/ci.md#det-eq-005) | [DET-TR-003, DET-EQ-107 sub-check](../../tools/symbolic/verify_ci.py) (label of a determinant from its occupied codes; elements between different labels vanish exactly when integrals of a nonsymmetric label product are zero); label selection of the spaces checked by the [verifier](../../tools/reference/ci-oracle.py) | [Labels](../design/ci.md#labels), [part A clarifications](../design/ci.md#clarified-in-implementation-m7-part-a) | Part A: label codes of [strings and blocks](../../modules/ci/src/space.cpp) | [typed checks](../../modules/ci/tests/test_spaces.cpp), [verifier](../../tools/reference/ci-oracle.py) | [Part A results](../verification/ci.md#part-a-results), [plan](../verification/ci.md) | Part A (blocks by label code and catalogue order) implemented 2026-12-19; [re-adaptation from M4 in part D](#ci-part-d) |
| Full-group labels: rotation generators and angular momentum ($\Lambda^2$, $\mathcal L^2$), restriction rule | Independent derivation from the M4 shell actions [`SYM-EQ-006`](../formulation/symmetry/point-groups.md#sym-eq-006), [`SYM-EQ-008`](../formulation/symmetry/point-groups.md#sym-eq-008), [`SYM-EQ-009`](../formulation/symmetry/point-groups.md#sym-eq-009) and general properties of the rotation group; no quantum-chemistry source | [M7](../notes/ci/m7-ci-notes.md#owner-decisions-on-the-review) | [`CI-EQ-112`](../derivations/ci/ci.md#ci-eq-112)–[`CI-EQ-119`](../derivations/ci/ci.md#ci-eq-119), [`CI-EQ-111`](../derivations/ci/ci.md#ci-eq-111) | [`CI-EQ-008`](../formulation/ci/ci.md#ci-eq-008)–[`CI-EQ-013`](../formulation/ci/ci.md#ci-eq-013) | [CI-TR-007 to CI-TR-010](../../tools/symbolic/verify_ci_angular.py) | [Generators](../design/ci.md#generators), [Labels](../design/ci.md#ci-part-e) | [Part E](#ci-part-e) | [Typed tests](../../modules/ci/tests/test_labels.cpp), [verifier](../../tools/reference/ci-oracle.py) | [Measurements](../verification/ci.md#part-e-results) | Implemented in part E |
| Subspace eigensolver, preconditioner and convergence | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest) (11.4.1)–(11.5.26); [Knowles and Handy (1989)](../references/bibliography.md#knowles-1989) (23)–(26) at maximal projection; for comparison (AI second reading, 2026-12-19): [Davidson (1975)](../references/bibliography.md#davidson-1975) pp. 90–91; [Knowles and Handy (1984)](../references/bibliography.md#knowles-handy-1984) (8)–(10), an approximate average | [M7](../notes/ci/m7-ci-notes.md) | [`DAV-EQ-101`](../derivations/ci/ci.md#dav-eq-101)–[`DAV-EQ-103`](../derivations/ci/ci.md#dav-eq-103) | [`DAV-EQ-001`](../formulation/ci/ci.md#dav-eq-001)–[`DAV-EQ-003`](../formulation/ci/ci.md#dav-eq-003) | [DAV-TR-001](../../tools/symbolic/verify_ci.py) | [Thresholds](../design/ci.md#thresholds) | [Spin-averaged diagonal](../../modules/ci/src/hamiltonian.cpp) | [Typed checks](../../modules/ci/tests/test_hamiltonian.cpp) | [Part B](../verification/ci.md#part-b-results) | Diagonal in B; [solver in part C](#ci-part-c) |
| Integral-file (FCIDUMP) converter | [Knowles and Handy (1989)](../references/bibliography.md#knowles-1989) pp. 80–81 | [M7](../notes/ci/m7-ci-notes.md) | [`CI-EQ-108`](../derivations/ci/ci.md#ci-eq-108) | [`CI-EQ-007`](../formulation/ci/ci.md#ci-eq-007) | [Independent readback](../../apps/ci/tests/roundtrip.py) | [Converter](../design/ci.md#integral-file-converter) | [Writer](../../apps/fcidump/main.cpp) | [CLI tests](../../apps/ci/tests/test_ci.py) | [Part F](../verification/ci.md#part-f-results) | Writer only, 2026-12-22 |

2026-12-19: AI-assisted documentation only (Pi, Claude Opus 5.5), from the
owner decisions of 2026-12-19, the design constraint of 2026-12-17, the
readings listed in the [M7 notes](../notes/ci/m7-ci-notes.md#sources-consulted)
and the existing MahoQC equations. No other quantum chemistry program's
source code was read, run or consulted; nothing was copied or translated;
no relevant prior source exposure was identified in this work. The ten
primary papers supplied by the owner on 2026-12-19 were read on page images
the same day by an AI second reader (Pi, Claude Opus 5.5; not a human
reviewer); the comparisons are cited in the derivation, the verdicts and
caveats are in the [notes](../notes/ci/m7-ci-notes.md#second-reading) and the
[verification record](../verification/ci.md#second-reading). One unsupported
statement (CIS total energies not size consistent) was withdrawn; no
equation changed. Drafting checks were scratch numerical computations outside the
repository and are not verification evidence.

2026-12-19, after review: the documents were revised by the same AI writer
(Pi, Claude Opus 5.5) for the owner decisions on the review (ROHF CIS rule,
angular-momentum labels, module and integral-file scope) and the items
settled in review, from the review findings, the judgement and further
readings of MEST pp. 535–537 and p. 623 recorded in the
[notes](../notes/ci/m7-ci-notes.md#sources-consulted). The angular-momentum
equations were derived from the M4 formulation without any external
quantum-chemistry source. No other quantum chemistry program's source code
was read; the scratch checks of the revision are drafting evidence only.

2026-12-19, part A: implemented by the same AI writer (Pi, Claude Opus 5.5)
from the MahoQC notes, derivation, formulation, design and verification plan
only: the `ci` module skeleton, strings of every group with colexicographic
ranks, blocks, replacement tables and signs, the spin operator, its
expectation value and the projector, the counts of SPN-EQ-002, the sector
spaces of CI-EQ-004 with the ROHF content of CI-EQ-110 and the RHF reduction,
the independent verifier and the symbolic script. No other quantum chemistry
program's source, library or output was read, run or consulted; no new
literature was read; no relevant prior source exposure was identified. The
design clarifications are marked in the
[design](../design/ci.md#clarified-in-implementation-m7-part-a).

<a id="ci-part-b"></a>
### M7 part B: Hamiltonian (2026-12-20)

AI assistance: Pi, GPT 6.3 astra. Implemented from MahoQC's M7 notes,
derivation, formulation and [design](../design/ci.md#clarified-in-implementation-m7-part-b),
using the M3 and M6 interfaces. No new literature reading, other quantum
chemistry program, external QC library, copied or translated implementation,
or relevant prior source exposure identified in this work.

- [Active transformation](../../modules/posthf/src/active.cpp) ([public API](../../modules/posthf/include/mahoqc/posthf/transform.hpp)):
  the [M6 quarters](../derivations/mp2/mp2.md#mp2-eq-109) with one restricted
  coefficient matrix; [`CI-EQ-108`](../derivations/ci/ci.md#ci-eq-108) for
  unique values and the [dense fill](../../modules/ci/src/integrals.cpp).
  The same file evaluates [`CI-EQ-002`](../formulation/ci/ci.md#ci-eq-002)
  via [M3 RHF](../formulation/scf/hartree-fock.md#rhf-eq-001).
- [Action and diagonals](../../modules/ci/src/hamiltonian.cpp) ([public API](../../modules/ci/include/mahoqc/ci/hamiltonian.hpp)):
  [`DET-EQ-003`](../formulation/ci/ci.md#det-eq-003) in the form of
  [`DET-EQ-105`](../derivations/ci/ci.md#det-eq-105),
  [`DET-EQ-004`](../formulation/ci/ci.md#det-eq-004) and
  [`DAV-EQ-003`](../formulation/ci/ci.md#dav-eq-003). The source and
  symbolic records are in the M7 rows above; see the [typed test](../../modules/ci/tests/test_hamiltonian.cpp),
  [independent verifier](../../tools/reference/ci-oracle.py) and
  [part B evidence](../verification/ci.md#part-b-results). The
  [review fixes](../verification/ci.md#part-b-review-results)
  extend only the typed checks and evidence for batched extraction, dense
  access and inactive Fock wiring (same assistance and source basis).

<a id="ci-part-c"></a>
### M7 part C: CI eigensolvers (2026-12-20)

AI assistance: Pi, GPT 6.3 astra. Implemented from the MahoQC documents
and the M7 source and symbolic records above, with no new literature
reading or equation. No other QC implementation, library or output was
consulted, copied or translated; no relevant prior source exposure was
identified in this work.

- [Block Davidson](../../modules/linalg/src/davidson.cpp) and its
  [operator interface](../../modules/linalg/include/mahoqc/linalg/davidson.hpp):
  [`DAV-EQ-101`](../derivations/ci/ci.md#dav-eq-101) and
  [`DAV-EQ-102`](../derivations/ci/ci.md#dav-eq-102) to
  [`DAV-EQ-001`](../formulation/ci/ci.md#dav-eq-001) and
  [`DAV-EQ-002`](../formulation/ci/ci.md#dav-eq-002). The
  [adapter](../../modules/ci/src/solver.cpp) supplies the B diagonal,
  [shifted action](../../modules/ci/src/hamiltonian.cpp) and A projector.
- [One-label solves](../../modules/ci/include/mahoqc/ci/solver.hpp) and
  [joint resolution](../../modules/ci/src/cluster.hpp):
  [`CI-EQ-111`](../derivations/ci/ci.md#ci-eq-111),
  [`CI-EQ-005`](../formulation/ci/ci.md#ci-eq-005),
  [`CI-EQ-006`](../formulation/ci/ci.md#ci-eq-006) and
  [`SPN-EQ-004`](../formulation/ci/ci.md#spn-eq-004). See the
  [design](../design/ci.md#eigensolvers), [typed tests](../../modules/ci/tests/test_solver.cpp),
  [exact bracket verifier](../../tools/reference/ci-oracle.py) and
  [measurements](../verification/ci.md#part-c-results).
- Part C review fix (AI assistance: Pi, GPT 6.3 astra): enforce the
  [final residual contract](../design/ci.md#eigensolvers) in the adapter;
  exercise [automatic dispatch](../../modules/ci/src/dispatch.hpp), iteration
  controls, direct energy comparisons and the CISD block mapping of
  [`SPN-EQ-106`](../derivations/ci/ci.md#spn-eq-106) in the same typed tests.
  See the [review evidence](../verification/ci.md#part-c-review). Same
  sources and equations; no external validation.

<a id="ci-part-d"></a>
### M7 part D: reference and orbitals (2026-12-21)

AI assistance: Pi, GPT 6.3 astra. Based on the M7 source and symbolic
records above and MahoQC's M3, M4 and M6 documents and interfaces. No new
literature reading, mathematical result or external validation. No other
quantum chemistry program's source, library or output was used, copied or
translated; no relevant prior source exposure was identified in this work.

- [Reference checks](../../modules/ci/src/reference.hpp): the [M6 gates](../design/mp2.md#gates)
  with [`ROH-EQ-002`](../formulation/scf/hartree-fock.md#roh-eq-002) for ROHF.
- [Partition](../../modules/ci/src/orbitals.cpp) and [public interface](../../modules/ci/include/mahoqc/ci/orbitals.hpp):
  [`CI-EQ-001`](../formulation/ci/ci.md#ci-eq-001),
  [`CI-EQ-101`](../derivations/ci/ci.md#ci-eq-101),
  [`CI-EQ-004`](../formulation/ci/ci.md#ci-eq-004) and
  [`DET-EQ-005`](../formulation/ci/ci.md#det-eq-005) via the
  [M4 sign subgroup](../../modules/symmetry/include/mahoqc/symmetry/geometry.hpp)
  and [adapted frame](../../modules/symmetry/include/mahoqc/symmetry/species.hpp).
  See [design](../design/ci.md#ci-part-d), [tests](../../modules/ci/tests/test_orbitals.cpp)
  and [measurements](../verification/ci.md#part-d-results).

<a id="ci-part-e"></a>
### M7 part E: full-group labels (2026-12-21)

AI assistance: Pi, GPT 6.3 astra. The M7 angular row above and the M4
rotation action are the source basis. No new literature reading, external
QC code, library or output, copying, translation or relevant prior source
exposure identified in this work.

- [M4 derivative](../../modules/symmetry/src/adapt.cpp) and [active projection](../../modules/ci/src/generators.hpp):
  [`CI-EQ-113`](../derivations/ci/ci.md#ci-eq-113) to
  [`CI-EQ-008`](../formulation/ci/ci.md#ci-eq-008) and
  [`CI-EQ-009`](../formulation/ci/ci.md#ci-eq-009), tested also via the
  [reference partition](../../modules/ci/tests/test_orbitals.cpp).
- [One-body action](../../modules/ci/src/hamiltonian.cpp), [images and recovery](../../modules/ci/src/angular.hpp),
  [cluster adapter](../../modules/ci/src/solver.cpp) and [finite restriction](../../modules/ci/src/restriction.cpp):
  [`CI-EQ-010`](../formulation/ci/ci.md#ci-eq-010) through
  [`CI-EQ-013`](../formulation/ci/ci.md#ci-eq-013) and the
  [restriction rule](../formulation/ci/ci.md#full-group-labels). See the
  [design clarification](../design/ci.md#ci-part-e) and [verification](../verification/ci.md#part-e-results).

Part E follow-up (2026-12-22), AI assistance: Pi, GPT 6.3 astra.
Owner decisions E-04 and E-05 clarify [label applicability](../formulation/ci/ci.md#full-group-labels)
using [skew adjoints](../derivations/ci/ci.md#ci-eq-115), the
[observable spectrum](../derivations/ci/ci.md#ci-eq-117) and coverage of
[spin counts](../formulation/ci/ci.md#ci-eq-005). See the [block interface](../../modules/ci/include/mahoqc/ci/solver.hpp),
[typed controls](../../modules/ci/tests/test_labels.cpp), [partition models](../../modules/ci/tests/test_orbitals.cpp)
and [follow-up measurements](../verification/ci.md#part-e-follow-up).
Same source basis and disclosure as above; no new external material or
relevant prior exposure identified.

### M7 part F: executables (2026-12-22)

AI assistance: Pi, GPT 6.3 astra. From the M7 sources, formulation and
checks above and the [executable design](../design/ci.md#ci-part-f), with
no new literature reading or external comparison. No competing QC source
consulted, copied or translated; no relevant prior source exposure identified.

- The [driver](../../apps/ci/main.cpp) uses [CI controls](../../apps/ci/input.hpp),
  [common SCF preparation](../../apps/common/scf_calculate.hpp), the part D
  partition and part B transform. Its [budget](../../apps/ci/plan.hpp) uses
  [replacement counts](../../modules/ci/src/strings.cpp) for the part A
  tables before the part C solve. [Output](../../apps/ci/report.hpp) keeps
  the part E angular gate and per-code restriction evidence. See the
  [CI manual](../manual/mahoqc-ci.md).
- [Export](../../apps/fcidump/main.cpp) uses the CI side-cars and
  [integral-file convention](../manual/mahoqc-fcidump.md). The
  [test-only reader](../../apps/ci/tests/roundtrip.py) uses the independent
  [determinant oracle](../../tools/reference/ci-oracle.py). See the
  [part F measurements](../verification/ci.md#part-f-results).

Part F review fixes (Pi, GPT 6.3 astra): the [planner boundary test](../../apps/ci/tests/test_plan.cpp)
checks simultaneous storage against the existing [solver](../../modules/ci/src/solver.cpp).
The [checked writer](../../modules/io/src/sidecar.cpp) adds [exclusive publication](../../modules/io/src/file_access.cpp)
with a [competing writer check](../../modules/io/tests/test_sidecar.cpp).
The [active transform](../../modules/posthf/src/active.cpp) distinguishes its
[range errors](../../modules/posthf/tests/test_transform.cpp) from MP2.
[CLI checks](../../apps/ci/tests/test_ci.py) cover the [scalar gate](../../modules/io/src/input.cpp),
root data and exports. See the [review evidence](../verification/ci.md#part-f-review).
Same MahoQC sources and independence declaration as above; no new mathematics.

<a id="ci-part-g"></a>
### M7 part G: regression and exit checks (2026-12-22)

AI assistance: Pi, GPT 6.3 astra. Based on the M7 sources and equations
above, [part G scope](../design/ci.md#implementation-parts) and existing
MahoQC [regression design](../design/regression-harness.md). No new
mathematics or literature reading. No competing QC source consulted,
copied or translated; no relevant prior source exposure identified.
The external observations below did not supply implementation choices,
reference files or tolerances.

- [Regression inputs and cases](../../regressions/M000007/README.md),
  [CI echo](../../tools/mahoqc_regression/tree.py), [case runner](../../tools/run-regression.py)
  and [CI checks](../../tools/mahoqc_regression/ci_checks.py) exercise the
  part F executables and [CI-EQ-106](../derivations/ci/ci.md#ci-eq-106).
  Self references and converter bytes: clean `a1a14591c8803fe703fe6b01d5c27bb8af7ca38c`,
  CODATA2022, one thread. See [measurements and negative controls](../verification/ci.md#regression-cases).
- [Samples](../../samples/M000007/README.md), [sample reader](../../modules/io/tests/check_input.cpp),
  [CI registration](../../.github/workflows/ci.yml) and [manual](../manual/README.md)
  cover the new user interfaces. The [external comparison](../verification/ci.md#external-ci)
  is independent of CTest.

**Independent source check, 2026-12-22.** Separate from the ten-paper review,
an AI second reader (Pi, OpenAI GPT-6.3 Astra) checked page images of MEST
and Knowles and Handy (1989). See [source fidelity](../verification/ci.md#source-fidelity)
and [interface facts](../notes/ci/m7-ci-notes.md#interface-reading). The owner
[authorized](../../SOURCE_INDEPENDENCE.md#interface-specifications-maintained-as-source)
only the printed pp. 80–81 interface facts, not implementation study. These include the
program listing on p. 81, read for format facts only; no code was copied, and the
writer predates this reading. The follow-up confirmed the namelist, pair and
field order, record tags, omissions and EOF: **ACCEPT**, no discrepancy with
[`CI-EQ-007`](../formulation/ci/ci.md#ci-eq-007) or the writer. Scalar last
and retention of allowed zeros are local. This is not the PySCF readback.
A human reading remains open.

MEST pp. 622–623 support the inactive matrix and energy respectively.
The nuclear addition follows [`CI-EQ-002`](../formulation/ci/ci.md#ci-eq-002),
not the core Fock example. MEST's spin-summed stationarity is specialized
to high spin in [`CI-EQ-104`](../derivations/ci/ci.md#ci-eq-104); its CID
result extends to the reference-connected CISD branch by fragment number
and parity in [`CI-EQ-107`](../derivations/ci/ci.md#ci-eq-107). The exchange
average and `MS2` agree with Knowles and Handy at maximal projection;
general projection, omission of the empty pair term in
[`DAV-EQ-103`](../derivations/ci/ci.md#dav-eq-103) and writing twice the
projection are local choices.

**Review and fix.** Pi (OpenAI GPT-6.3 Astra) reviewed, judged and repaired
the verification tools and prose using MahoQC documents and the supplied
readings, without new source inspection. No relevant prior exposure
identified; no competing implementation used, copied or translated.
The [review record](../verification/ci.md#part-g-fix) separates the
[`SPN-EQ-004`](../formulation/ci/ci.md#spn-eq-004) regression checks,
request-driven [offline comparator](../../tools/blackbox/compare-ci.py)
and timing observations. No product, equation or archive changes.

<a id="ci-dense-shift"></a>
### M7: dense solves independent of the BLAS kernel (2026-12-22)

AI assistance: Pi, Claude Opus 5.6. From a failure of MahoQC's own GitHub CI,
measurements of MahoQC executables and the sources recorded for part C. No
new literature, no other quantum chemistry program consulted, no code copied
or translated, no relevant prior source exposure identified. No equation or
identifier changes: a constant shift leaves eigenvectors and residuals
unchanged, and the returned value is the one-vector case of
[`DAV-EQ-001`](../formulation/ci/ci.md#dav-eq-001).

- [Dense solver](../../modules/ci/src/solver.cpp) and its
  [design](../design/ci.md#dense-shift).
- [Typed test](../../modules/ci/tests/test_solver.cpp) (`common_offset`: analytic
  open-chain and ring spectra, with an unshifted negative control) and the
  [second-kernel run](../../apps/ci/CMakeLists.txt) `ci-precision-nehalem`, both
  required in the [CI](../../.github/workflows/ci.yml).
- [Cause, measurements and mutations](../verification/ci.md#dense-backend-fix).

<a id="reduced-density-matrices-m8"></a>
## Reduced density matrices (M8)

| Topic | Source references | Notes | Derivation | Normative equations | Symbolic verification | Design | Implementation | Tests | Verification | Status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Construction, selection rules, traces, contractions, spin sums | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest) (1.7.4)–(1.7.6), (2.7.8)–(2.7.13); independent derivation of the string form | [M8](../notes/rdm/m8-rdm-notes.md) | [`RDM-EQ-101`](../derivations/rdm/rdm.md#rdm-eq-101)–[`RDM-EQ-104`](../derivations/rdm/rdm.md#rdm-eq-104) | [`RDM-EQ-001`](../formulation/rdm/rdm.md#rdm-eq-001)–[`RDM-EQ-009`](../formulation/rdm/rdm.md#rdm-eq-009) | RDM-TR-001, RDM-TR-002, [`verify_rdm.py`](../../tools/symbolic/verify_rdm.py) | [Construction](../design/rdm.md#construction) | Part A: [`density.hpp`](../../modules/rdm/include/mahoqc/rdm/density.hpp), [`derived.hpp`](../../modules/rdm/include/mahoqc/rdm/derived.hpp). Part B: [`ci/density.hpp`](../../modules/ci/include/mahoqc/ci/density.hpp), [`density_kernel.hpp`](../../modules/ci/src/density_kernel.hpp), orders 1 and 2. Part C: orders 3 and 4 and the memory charge, same files. Part D: transition matrices, same files | [`rdm` tests](../../modules/rdm/tests/test_density.cpp) and [`ci` tests](../../modules/ci/tests/test_density.cpp) against [`rdm-oracle.py`](../../tools/reference/rdm-oracle.py) | [Record A](../verification/rdm.md#record-part-a), [record B](../verification/rdm.md#record-part-b), [record C](../verification/rdm.md#record-part-c), [record D](../verification/rdm.md#record-part-d), [record E](../verification/rdm.md#record-part-e), [record F](../verification/rdm.md#record-part-f), [plan](../verification/rdm.md#independent-verifier) | Documents accepted by the owner 2026-12-23; part A implemented, reviewed and corrected; part B implemented, reviewed and corrected; part C implemented, reviewed and corrected; part D implemented, reviewed and corrected; part E (executable) reviewed and judged on 2026-12-24; part F (regressions, samples, external comparison, second source reading) reviewed and judged on 2026-12-24; M8 not closed |
| Energy, spin, one-body squares, squared Hamiltonian | Independent derivation; [Zhao et al.](../references/bibliography.md#zhao-2004) (3), (21) for comparison | [M8](../notes/rdm/m8-rdm-notes.md) | [`RDM-EQ-105`](../derivations/rdm/rdm.md#rdm-eq-105)–[`RDM-EQ-109`](../derivations/rdm/rdm.md#rdm-eq-109) | [`RDM-EQ-010`](../formulation/rdm/rdm.md#rdm-eq-010)–[`RDM-EQ-013`](../formulation/rdm/rdm.md#rdm-eq-013), [`RDM-EQ-025`](../formulation/rdm/rdm.md#rdm-eq-025) | RDM-TR-003, [`verify_rdm.py`](../../tools/symbolic/verify_rdm.py) | [Tolerances](../design/rdm.md#thresholds) | Part A: [`derived.hpp`](../../modules/rdm/include/mahoqc/rdm/derived.hpp), energy and spin. Part C: squared Hamiltonian in the tests. Part D: one-body squares in the tests | [`test_density.cpp`](../../modules/rdm/tests/test_density.cpp) against [`rdm-oracle.py`](../../tools/reference/rdm-oracle.py) | [Record](../verification/rdm.md#record-part-a), [record C](../verification/rdm.md#record-part-c), [record D](../verification/rdm.md#record-part-d), [record E](../verification/rdm.md#record-part-e), [record F](../verification/rdm.md#record-part-f), [plan](../verification/rdm.md#invariances) | Documents accepted by the owner 2026-12-23; part A implemented, reviewed and corrected; part C implemented, reviewed and corrected; part D implemented, reviewed and corrected; part E (executable) reviewed and judged on 2026-12-24; part F (regressions, samples, external comparison, second source reading) reviewed and judged on 2026-12-24; M8 not closed |
| One determinant, inactive orbitals, natural orbitals | [Löwdin (1955)](../references/bibliography.md#lowdin-1955) p. 1513; [Coleman (1963)](../references/bibliography.md#coleman-1963) p. 670 (names, normalization), p. 685 Thm. 9.3 (ensemble, one-body) and (9.8) (one determinant) | [M8](../notes/rdm/m8-rdm-notes.md) | [`RDM-EQ-110`](../derivations/rdm/rdm.md#rdm-eq-110)–[`RDM-EQ-111`](../derivations/rdm/rdm.md#rdm-eq-111) | [`RDM-EQ-014`](../formulation/rdm/rdm.md#rdm-eq-014)–[`RDM-EQ-016`](../formulation/rdm/rdm.md#rdm-eq-016) | RDM-TR-005, [`verify_rdm.py`](../../tools/symbolic/verify_rdm.py) | [Output](../design/rdm.md) | Part A: [`derived.hpp`](../../modules/rdm/include/mahoqc/rdm/derived.hpp), natural orbitals | [`test_density.cpp`](../../modules/rdm/tests/test_density.cpp); part D: [`ci` tests](../../modules/ci/tests/test_states.cpp) of CI states | [Record](../verification/rdm.md#record-part-a), [record D](../verification/rdm.md#record-part-d), [record E](../verification/rdm.md#record-part-e), [record F](../verification/rdm.md#record-part-f), [plan](../verification/rdm.md#analytic-cases) | Documents accepted by the owner 2026-12-23; part A implemented, reviewed and corrected; part D implemented, reviewed and corrected; part E (executable) reviewed and judged on 2026-12-24; part F (regressions, samples, external comparison, second source reading) reviewed and judged on 2026-12-24; M8 not closed |
| N-representability conditions | Independent derivation, compared with [Garrod and Percus (1964)](../references/bibliography.md#garrod-percus-1964) (5.7)–(5.15); [Erdahl (1978)](../references/bibliography.md#erdahl-1978) pp. 715–717 (restricted precedent, no explicit matrices); [Nakata et al. (2001)](../references/bibliography.md#nakata-2001) (2.13)–(2.16); [Zhao et al. (2004)](../references/bibliography.md#zhao-2004) (8)–(17); [Nakata et al. (2008)](../references/bibliography.md#nakata-2008) pp. 164113-3, 164113-4 | [M8](../notes/rdm/m8-rdm-notes.md) | [`RDM-EQ-112`](../derivations/rdm/rdm.md#rdm-eq-112)–[`RDM-EQ-116`](../derivations/rdm/rdm.md#rdm-eq-116) | [`RDM-EQ-017`](../formulation/rdm/rdm.md#rdm-eq-017)–[`RDM-EQ-022`](../formulation/rdm/rdm.md#rdm-eq-022) | RDM-TR-004, [`verify_rdm.py`](../../tools/symbolic/verify_rdm.py) | [Input](../design/rdm.md#input) | Part A: [`conditions.hpp`](../../modules/rdm/include/mahoqc/rdm/conditions.hpp). Part D: T2 and T2' from one matrix, same file | [`test_density.cpp`](../../modules/rdm/tests/test_density.cpp); part D: [`ci` tests](../../modules/ci/tests/test_states.cpp) of CI states, both against [`rdm-oracle.py`](../../tools/reference/rdm-oracle.py) | [Record](../verification/rdm.md#record-part-a), [record D](../verification/rdm.md#record-part-d), [record E](../verification/rdm.md#record-part-e), [record F](../verification/rdm.md#record-part-f), [plan](../verification/rdm.md#mathematical-checks) | Documents accepted by the owner 2026-12-23; part A implemented, reviewed and corrected; part D implemented, reviewed and corrected; part E (executable) reviewed and judged on 2026-12-24; part F (regressions, samples, external comparison, second source reading) reviewed and judged on 2026-12-24; M8 not closed |
| Sensitivity and packed index | Independent derivation | [M8](../notes/rdm/m8-rdm-notes.md) | [`RDM-EQ-117`](../derivations/rdm/rdm.md#rdm-eq-117)–[`RDM-EQ-118`](../derivations/rdm/rdm.md#rdm-eq-118) | [`RDM-EQ-023`](../formulation/rdm/rdm.md#rdm-eq-023)–[`RDM-EQ-024`](../formulation/rdm/rdm.md#rdm-eq-024) | RDM-TR-006, RDM-TR-007, [`verify_rdm.py`](../../tools/symbolic/verify_rdm.py) | [Side-cars](../design/rdm.md#side-cars) | Part A: [`packed.hpp`](../../modules/rdm/include/mahoqc/rdm/packed.hpp), packed index | [`test_packed.cpp`](../../modules/rdm/tests/test_packed.cpp) | [Record](../verification/rdm.md#record-part-a), [record E](../verification/rdm.md#record-part-e), [record F](../verification/rdm.md#record-part-f), [plan](../verification/rdm.md#precision) | Documents accepted by the owner 2026-12-23; part A implemented, reviewed and corrected; part E (files) reviewed and judged on 2026-12-24; part F (regressions, samples, external comparison, second source reading) reviewed and judged on 2026-12-24; M8 not closed |

2026-12-23: AI-assisted documentation only (Pi, Claude Opus 5.6), from the owner
decisions of 2026-12-23, the readings listed in the
[M8 notes](../notes/rdm/m8-rdm-notes.md#sources-consulted) and the existing MahoQC
equations. No other quantum chemistry program's source code was read, run or
consulted; nothing was copied or translated; no relevant prior source exposure was
identified in this work. The conditions were derived first and then compared with the
printed ones.

2026-12-23: review by a separate session (Pi, Claude Opus 5.6) with its own exact
checks, judgement by Pi, GPT-6.3 Astra, and corrections by Pi, Claude Opus 5.6. The
judge read page images of Nakata et al. (2001) p. 8283, (2008) pp. 164113-2 to
164113-4, Zhao et al. (2004) pp. 2097–2098 and Coleman (1963) p. 685. This is not a
second reading of all M8 sources; the remaining source checks belong to part F. No
source code of another quantum chemistry program was read. The [scratch checks](../notes/rdm/m8-rdm-notes.md#scratch-checks)
lie outside the repository and are not verification evidence.

2026-12-23: part A, the module [`rdm`](../../modules/rdm), the verifier
[`rdm-oracle.py`](../../tools/reference/rdm-oracle.py) with its fixture and the exact
checks [`verify_rdm.py`](../../tools/symbolic/verify_rdm.py), implemented with AI
assistance (Pi, Claude Opus 5.6) from the accepted formulation and design. The
measurements are in the [record](../verification/rdm.md#record-part-a). No other
quantum chemistry program's source code was read, run or consulted; nothing was
copied or translated; no relevant prior source exposure was identified in this work.

The implementation of part A then went through three separate AI-assisted steps, which
are not the documentation review above:

- 2026-12-23, review of the code, tests and verifier: Pi, Claude Opus 5.6, read-only.
  No wrong number, sign or conjugation was found; five minor findings.
- 2026-12-23, judgement of the findings, with further ones of its own: Pi, GPT-6.3 Astra.
- 2026-12-23, corrections: Pi, Claude Opus 5.6, recorded with their tests and mutations
  under [corrections](../verification/rdm.md#record-part-a-fixes). No equation,
  accepted decision, tolerance or fixture value changed.

The corrections were made from the MahoQC documents and the judgement only. No other
quantum chemistry program's source code was read, run or consulted for them; nothing
was copied or translated; no relevant prior source exposure was identified.

2026-12-23: part B, the [construction](../../modules/ci/include/mahoqc/ci/density.hpp) of orders 1
and 2 from CI vectors ([`RDM-EQ-004`](../formulation/rdm/rdm.md#rdm-eq-004)) and the
[limits](../../modules/rdm/include/mahoqc/rdm/limits.hpp) of the rounding checks, implemented with AI
assistance (Pi, Claude Opus 5.6) from the accepted formulation and design.
The [calibration plan](../verification/rdm.md#calibration-plan-b) was written before the
[measurements](../verification/rdm.md#calibration-results-b). No other quantum chemistry program's
source code was read, run or consulted; nothing was copied or translated; no relevant prior source
exposure was identified in this work.

Part B was reviewed with AI assistance:

- 2026-12-23, review: Pi, Claude Opus 5.6; judgement of the findings: Pi, GPT 6.3 Astra.
- 2026-12-23, corrections: Pi, Claude Opus 5.6, recorded with their tests and mutations
  under [corrections](../verification/rdm.md#record-part-b-fixes). No equation, accepted
  decision, limit, calibration case or measured value changed.

The corrections were made from the MahoQC documents and the judgement only. No other
quantum chemistry program's source code was read, run or consulted for them; nothing
was copied or translated; no relevant prior source exposure was identified.

2026-12-23: part C, the [construction](../../modules/ci/include/mahoqc/ci/density.hpp) of orders 3
and 4 with the unchanged kernel, the memory charge, the tests of
[`RDM-EQ-013`](../formulation/rdm/rdm.md#rdm-eq-013) and
[`RDM-EQ-025`](../formulation/rdm/rdm.md#rdm-eq-025) and the calibration of these orders, implemented
with AI assistance (Pi, Claude Opus 5.6) from the accepted formulation and design. The
[calibration plan](../verification/rdm.md#calibration-plan-c) was written before the
[measurements](../verification/rdm.md#calibration-results-c). No other quantum chemistry program's source
code was read, run or consulted; nothing was copied or translated; no relevant prior source
exposure was identified in this work.

Part C was reviewed with AI assistance:

- 2026-12-23, review: Pi, Claude Opus 5.6; judgement of the findings: Pi, GPT 6.3 Astra.
- 2026-12-23, corrections: Pi, Claude Opus 5.6, recorded with their tests and mutations
  under [corrections](../verification/rdm.md#record-part-c-fixes). No library code, equation,
  accepted decision, limit or measured value of the calibration changed.

The corrections were made from the MahoQC documents and the judgement only. No other
quantum chemistry program's source code was read, run or consulted for them; nothing
was copied or translated; no relevant prior source exposure was identified.

2026-12-23: part D, the [transition matrices](../../modules/ci/include/mahoqc/ci/density.hpp)
([`RDM-EQ-003`](../formulation/rdm/rdm.md#rdm-eq-003), [`RDM-EQ-004`](../formulation/rdm/rdm.md#rdm-eq-004)), the
[sizes](../../modules/rdm/include/mahoqc/rdm/memory.hpp) of the eigenvalue step, the tests of natural orbitals, conditions and
invariances of CI states and the last calibration, implemented with AI assistance (Pi, Claude Opus 5.6) from the
accepted formulation and design. The [calibration plan](../verification/rdm.md#calibration-plan-d) was written before the
[measurements](../verification/rdm.md#calibration-results-d). There is no new mathematics. No other quantum chemistry program's
source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this
work.

Part D was reviewed with AI assistance:

- 2026-12-24, review: Pi, Claude Opus 5.6; judgement of the findings: Pi, GPT 6.3 Astra.
- 2026-12-24, corrections: Pi, Claude Opus 5.6, recorded with their tests and mutations
  under [corrections](../verification/rdm.md#record-part-d-fixes). The workspace query of
  [`linalg`](../design/linear-algebra.md#symmetric-eigen-workspace) checks its range first. No equation, accepted
  decision, limit or measured value of the calibration changed.

The corrections were made from the MahoQC documents and the judgement only. No other
quantum chemistry program's source code was read, run or consulted for them; nothing
was copied or translated; no relevant prior source exposure was identified.

2026-12-24: part E, the input `ci.density` of [`mahoqc-ci`](../../apps/ci/density_report.hpp) with its output, files, checks and
[memory plan](../../apps/ci/density_plan.hpp), the staged [side-car files](../../modules/io/include/mahoqc/io/sidecar.hpp), the independent
[reader](../../apps/ci/tests/density_reader.py) and the [manual](../manual/mahoqc-ci.md), implemented with AI assistance (Pi, Claude Opus 5.6)
from the accepted formulation and design. The size of an MPFR number in the memory plan of M7 is corrected (owner decision of
2026-12-23). There is no new mathematics. The [record](../verification/rdm.md#record-part-e) lists the tests. No other
quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source
exposure was identified in this work.

2026-12-24: corrections to part E after a review (Pi, Claude Opus 5.6) and a judgement (Pi, GPT 6.3 Astra), made with AI
assistance (Pi, Claude Opus 5.6). They change [tests](../../apps/ci/tests/test_density.cpp) and documents, not the program, a
formula or a limit: independent values for every condition block, the arguments of the limits, the traces of a pair, the memory left
to a solver, and statements about memory, files, checks and errors ([corrections](../verification/rdm.md#record-part-e-fixes)). No other
quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source
exposure was identified in this work.

2026-12-24, after part E: the [size of a stored number](../design/scalar-types.md#stored-size) is defined once in
[`core`](../../modules/core/include/mahoqc/core/stored_bytes.hpp) and used by `rdm` and by the plans of `posthf` (M6 and the
integral transformation of M7), which left out one word of each MPFR number (owner decision of 2026-12-24). Reviewed and
judged on 2026-12-24. AI assistance: implementation, review and documentation fixes by Pi, Claude Opus 5.6; judgement by Pi,
GPT 6.3 Astra. The sources are the MahoQC documents, the documented interface of MPFR and measured allocations. The owner
specified the accounting rule first, but the code was edited before the design update was written, contrary to the required
sequence. There is no new mathematics. The [record](../verification/mp2.md#stored-size) lists the tests and mutations. No other
quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source
exposure was identified in this work.

2026-12-24: part F, the [regression cases](../../regressions/M000008/README.md) with their
[checks](../../tools/mahoqc_regression/density_checks.py), the [samples](../../samples/M000008/README.md), the
[external comparison](../../tools/blackbox/compare-rdm.py) and the re-reading of the manual, with AI assistance (Pi, Claude Opus 5.6)
from the accepted formulation, design and verification plan. The conventions of PySCF were taken from its published web documentation
only, listed with the date of access in the [plan](../verification/rdm.md#external-rdm-documentation); its source code, installed files and internal tests were not
read. No external number is a reference of a regression. There is no new mathematics and no change of a program. The [record](../verification/rdm.md#record-part-f)
lists results and what they do not show. The second reading of the sources is separate work and not part of this entry. No quantum
chemistry program's source code was read; nothing was copied or translated; no relevant prior source exposure was identified in this work.

2026-12-24: second reading of the M8 sources by a separate AI reader (Pi, GPT-6.3 Astra; not a human) on rendered page images of the
cited MEST sections and all seven papers, the pages read by the earlier judge included
([scope and result](../notes/rdm/m8-rdm-notes.md#second-reading)). This is evidence of source fidelity, not of the implementation. The
conditions on two particles are necessary; that they hold does not prove representability. The attribution of T2' stays secondary.

2026-12-24: review of part F (Pi, Claude Opus 5.6), judgement (Pi, GPT-6.3 Astra) and corrections (Pi, Claude Opus 5.6). They change the
[harness checks](../design/regression-harness.md#density-checks) and their tests, a guard of the offline tool, and documents
([corrections](../verification/rdm.md#record-part-f-fixes)); no program, equation, limit or reference. No other quantum
chemistry program's source code was read, run or consulted for the corrections; nothing was copied or translated; no relevant prior source
exposure was identified in this work.

<a id="coupled-cluster-m9"></a>
## Coupled cluster (M9)

| Topic | Source references | Notes | Derivation | Normative equations | Symbolic verification | Design | Implementation | Tests | Verification | Status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Projected equations, dressing, spin orbitals | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest) (13.2.5)–(13.2.42), (13.7.20)–(13.7.40); [Purvis and Bartlett](../references/bibliography.md#purvis-bartlett-1982) (3)–(15), Tables I–III, [Stanton et al.](../references/bibliography.md#stanton-1991) (1)–(13) and, for ROHF, [Rittby and Bartlett](../references/bibliography.md#rittby-1988) (4)–(8), for comparison; independent derivation of the spin-orbital equations | [M9](../notes/cc/m9-cc-notes.md) | [`CC-EQ-101`](../derivations/cc/cc.md#cc-eq-101)–[`CC-EQ-105`](../derivations/cc/cc.md#cc-eq-105), [`CC-EQ-118`](../derivations/cc/cc.md#cc-eq-118) | [`CC-EQ-001`](../formulation/cc/cc.md#cc-eq-001)–[`CC-EQ-011`](../formulation/cc/cc.md#cc-eq-011) | CC-TR-001, CC-TR-002, [`verify_cc.py`](../../tools/symbolic/verify_cc.py) | [Residual](../design/cc.md#residual) | [`residual.cpp`](../../modules/cc/src/residual.cpp), in spin blocks | [`test_residual.cpp`](../../modules/cc/tests/test_residual.cpp), [`spin_orbital.hpp`](../../modules/cc/tests/spin_orbital.hpp) | [Plan](../verification/cc.md#independent-verifier), [record](../verification/cc.md#record-part-b-first-step) | Residual implemented, reviewed and judged (part B, first step). Equations: Accepted by the owner on 2026-12-24; reviewed, judged, revised and rechecked 2026-12-24 by AI |
| Spin blocks | Independent derivation | [M9](../notes/cc/m9-cc-notes.md) | [`CC-EQ-106`](../derivations/cc/cc.md#cc-eq-106), [`CC-EQ-116`](../derivations/cc/cc.md#cc-eq-116), [`CC-EQ-117`](../derivations/cc/cc.md#cc-eq-117) | [`CC-EQ-012`](../formulation/cc/cc.md#cc-eq-012)–[`CC-EQ-017`](../formulation/cc/cc.md#cc-eq-017) | CC-TR-003, [`verify_cc.py`](../../tools/symbolic/verify_cc.py) | [Formulations](../design/cc.md#formulations) | [`residual.cpp`](../../modules/cc/src/residual.cpp) | [`test_residual.cpp`](../../modules/cc/tests/test_residual.cpp) | [Plan](../verification/cc.md#independent-verifier), [record](../verification/cc.md#record-part-b-first-step) | Implemented, reviewed and judged (part B, first step). Equations: Accepted by the owner on 2026-12-24; reviewed, judged, revised and rechecked 2026-12-24 by AI |
| Closed-shell equations | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest) (13.7.18) for the stationary RHF energy and (13.7.80)–(13.7.105) for the residuals and [Koch et al.](../references/bibliography.md#koch-1996) (9)–(32) and [Scuseria, Janssen and Schaefer](../references/bibliography.md#scuseria-1988) (4)–(6), (18)–(26), Tables I–II, for comparison | [M9](../notes/cc/m9-cc-notes.md) | [`CC-EQ-106`](../derivations/cc/cc.md#cc-eq-106), [`CC-EQ-107`](../derivations/cc/cc.md#cc-eq-107) | [`CC-EQ-018`](../formulation/cc/cc.md#cc-eq-018)–[`CC-EQ-021`](../formulation/cc/cc.md#cc-eq-021) | CC-TR-004, [`verify_cc.py`](../../tools/symbolic/verify_cc.py) | [Formulations](../design/cc.md#formulations) | [`closed_shell.cpp`](../../modules/cc/src/closed_shell.cpp) | [`test_closed_shell.cpp`](../../modules/cc/tests/test_closed_shell.cpp) | [Plan](../verification/cc.md#invariances), [record](../verification/cc.md#record-part-c) | Implemented (part C), reviewed and judged. Equations: Accepted by the owner on 2026-12-24; reviewed, judged, revised and rechecked 2026-12-24 by AI |
| Norm, step, derivative, energy error | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest) (13.4.4)–(13.4.13); [Purvis and Bartlett](../references/bibliography.md#purvis-bartlett-1982) (17)–(19) and [Scuseria, Lee and Schaefer](../references/bibliography.md#scuseria-1986) Section 2 for comparison; independent derivation of the norm and the error | [M9](../notes/cc/m9-cc-notes.md) | [`CC-EQ-115`](../derivations/cc/cc.md#cc-eq-115) | [`CC-EQ-022`](../formulation/cc/cc.md#cc-eq-022)–[`CC-EQ-024`](../formulation/cc/cc.md#cc-eq-024) | CC-TR-002, [`verify_cc.py`](../../tools/symbolic/verify_cc.py) | [Solver](../design/cc.md#solver) | [`solver.hpp`](../../modules/cc/src/solver.hpp), norm and step in spin blocks; the derivative is not evaluated in M9 | [`test_solver.cpp`](../../modules/cc/tests/test_solver.cpp), [`test_molecules.cpp`](../../modules/cc/tests/test_molecules.cpp) | [Plan](../verification/cc.md#precision), [record](../verification/cc.md#record-part-b-second-step) | Solver implemented, reviewed and judged (part B, second step). Equations: Accepted by the owner on 2026-12-24; reviewed, judged, revised and rechecked 2026-12-24 by AI |
| Frozen core, ROHF reference, semicanonical orbitals | Independent derivation; [Watts, Gauss and Bartlett](../references/bibliography.md#watts-1993) Section II, (55), (63) for comparison, Section V (p. 8726) for the order of semicanonical step and freezing with ROHF | [M9](../notes/cc/m9-cc-notes.md) | [`CC-EQ-108`](../derivations/cc/cc.md#cc-eq-108), [`CC-EQ-109`](../derivations/cc/cc.md#cc-eq-109), [`CC-EQ-119`](../derivations/cc/cc.md#cc-eq-119) | [`CC-EQ-025`](../formulation/cc/cc.md#cc-eq-025)–[`CC-EQ-027`](../formulation/cc/cc.md#cc-eq-027) | CC-TR-005, CC-TR-006, [`verify_cc.py`](../../tools/symbolic/verify_cc.py) | [Reference](../design/cc.md#reference) | [`scf_reference.cpp`](../../modules/cc/src/scf_reference.cpp), [`forbidden.cpp`](../../modules/cc/src/forbidden.cpp), [`scf.cpp`](../../modules/scf/src/scf.cpp) (`canonicalize`) | [`test_reference.cpp`](../../modules/cc/tests/test_reference.cpp), [`check_converged_oracle.py`](../../modules/cc/tests/check_converged_oracle.py), [`test_scf.cpp`](../../modules/scf/tests/test_scf.cpp) | [Plan](../verification/cc.md#invariances), [record](../verification/cc.md#record-part-d) | Mathematics and design accepted by the owner on 2026-12-24; reviewed, judged, revised and rechecked 2026-12-24 by AI; part D implemented, reviewed and judged |
| Triples correction | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest) (14.6.49)–(14.6.64) for the closed shell without the Fock term, (14.4.65)–(14.4.71) and (14.6.6)–(14.6.9) for the orders with a Brillouin reference; [Raghavachari et al.](../references/bibliography.md#raghavachari-1989) (14), Table 1, and [Watts, Gauss and Bartlett](../references/bibliography.md#watts-1993) (16)–(29) and, for canonical RHF, [Rendell, Lee and Komornicki](../references/bibliography.md#rendell-1991) (3)–(18) for comparison; independent derivation | [M9](../notes/cc/m9-cc-notes.md) | [`CC-EQ-110`](../derivations/cc/cc.md#cc-eq-110)–[`CC-EQ-114`](../derivations/cc/cc.md#cc-eq-114), [`CC-EQ-120`](../derivations/cc/cc.md#cc-eq-120)–[`CC-EQ-122`](../derivations/cc/cc.md#cc-eq-122) | [`CC-EQ-028`](../formulation/cc/cc.md#cc-eq-028)–[`CC-EQ-034`](../formulation/cc/cc.md#cc-eq-034) | CC-TR-007 to CC-TR-009, [`verify_cc.py`](../../tools/symbolic/verify_cc.py) | [Triples](../design/cc.md#triples) | [`triples.cpp`](../../modules/cc/src/triples.cpp), [`triples.hpp`](../../modules/cc/src/triples.hpp) (range of the sums), [`memory.cpp`](../../modules/cc/src/memory.cpp) (plan) | [`test_triples.cpp`](../../modules/cc/tests/test_triples.cpp), [`triples_model.hpp`](../../modules/cc/tests/triples_model.hpp) ([`CC-EQ-030`](../formulation/cc/cc.md#cc-eq-030)), [`test_memory.cpp`](../../modules/cc/tests/test_memory.cpp), [`test_molecules.cpp`](../../modules/cc/tests/test_molecules.cpp), [`test_reference.cpp`](../../modules/cc/tests/test_reference.cpp), [`check_converged_oracle.py`](../../modules/cc/tests/check_converged_oracle.py) | [Plan](../verification/cc.md#order-test), [record](../verification/cc.md#record-part-e) | Implemented (part E), reviewed and judged. Equations: Accepted by the owner on 2026-12-24; reviewed, judged, revised and rechecked 2026-12-24 by AI |
| Closed-shell singles diagnostic | [Lee and Taylor](../references/bibliography.md#lee-taylor-1989) (1); counting of amplitudes and electrons by MahoQC; [Jayatilaka and Lee](../references/bibliography.md#jayatilaka-1993) (50), (51) read, not used | [M9](../notes/cc/m9-cc-notes.md#t1-notes) | Definition | [`CC-EQ-036`](../formulation/cc/cc.md#cc-eq-036) | None | [Output](../design/cc.md#t1-diagnostic) | [`diagnostics.cpp`](../../modules/cc/src/diagnostics.cpp) | [`test_closed_shell.cpp`](../../modules/cc/tests/test_closed_shell.cpp) | [Plan](../verification/cc.md#invariances), [record](../verification/cc.md#record-part-c) | Implemented (part C), reviewed and judged. Equations: Accepted by the owner on 2026-12-24; reviewed, judged, revised and rechecked 2026-12-24 by AI |
| Ladder from AO integrals | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest) (13.7.106)–(13.7.109) and [Koch et al.](../references/bibliography.md#koch-1996) (35)–(43) for the virtual pairs | [M9](../notes/cc/m9-cc-notes.md) | [Ladder](../derivations/cc/cc.md#ladder-derivation), [`CC-EQ-123`](../derivations/cc/cc.md#cc-eq-123) | [`CC-EQ-035`](../formulation/cc/cc.md#cc-eq-035) | CC-TR-010, [`verify_cc.py`](../../tools/symbolic/verify_cc.py) | [Interface](../design/cc.md#contraction-interface) | [`ao_backend.cpp`](../../modules/cc/src/ao_backend.cpp), contraction; [`residual.cpp`](../../modules/cc/src/residual.cpp), its use in spin blocks | [`test_contraction.cpp`](../../modules/cc/tests/test_contraction.cpp), [`test_dense_backend.cpp`](../../modules/cc/tests/test_dense_backend.cpp), [`test_residual.cpp`](../../modules/cc/tests/test_residual.cpp) | [Plan](../verification/cc.md#coverage), [record](../verification/cc.md#record-part-a-module), [record](../verification/cc.md#record-part-b-first-step) | Contraction and its use in the residual implemented, reviewed and judged. Equations accepted by the owner on 2026-12-24; reviewed, judged, revised and rechecked 2026-12-24 by AI |
| Neutral interfaces: reference measurements and core selection, rank decision, bordered DIIS system | None new; extraction of the M3 and M6 code | None | Existing | [`MP2-EQ-008`](../formulation/mp2/mp2.md#mp2-eq-008), [`DII-EQ-002`](../formulation/scf/hartree-fock.md#dii-eq-002) | None new | [Neutral interfaces](../design/cc.md#neutral-interfaces) | [`reference.cpp`](../../modules/posthf/src/reference.cpp), [`rank.cpp`](../../modules/posthf/src/rank.cpp), [`extrapolation.cpp`](../../modules/scf/src/extrapolation.cpp) | [`test_reference.cpp`](../../modules/posthf/tests/test_reference.cpp), [`test_rank.cpp`](../../modules/posthf/tests/test_rank.cpp), [`test_extrapolation.cpp`](../../modules/scf/tests/test_extrapolation.cpp) | [Record](../verification/cc.md#record-part-a-first-step) | Implemented, reviewed and judged |
| Amplitudes, contraction interface and backends | None new | None | Existing | [`CC-EQ-006`](../formulation/cc/cc.md#cc-eq-006), [`CC-EQ-012`](../formulation/cc/cc.md#cc-eq-012), [`CC-EQ-035`](../formulation/cc/cc.md#cc-eq-035) | None new | [Amplitudes](../design/cc.md#amplitudes), [interface](../design/cc.md#contraction-interface), [AO backend](../design/cc.md#ao-backend) | [`amplitudes.hpp`](../../modules/cc/include/mahoqc/cc/amplitudes.hpp), [`contraction.hpp`](../../modules/cc/include/mahoqc/cc/contraction.hpp), [`ao_backend.cpp`](../../modules/cc/src/ao_backend.cpp) | [`test_contraction.cpp`](../../modules/cc/tests/test_contraction.cpp), [`test_dense_backend.cpp`](../../modules/cc/tests/test_dense_backend.cpp), [`test_workspace.cpp`](../../modules/cc/tests/test_workspace.cpp) | [Record](../verification/cc.md#record-part-a-module) | Implemented, reviewed and judged |
| Regression cases, samples, external comparison | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest) p. 673, [Watts, Gauss and Bartlett](../references/bibliography.md#watts-1993) Table I, [Bauschlicher and Taylor](../references/bibliography.md#bauschlicher-taylor-1986) Tables I–II (values) | [M9](../notes/cc/m9-cc-notes.md) | None new | [`CC-EQ-011`](../formulation/cc/cc.md#cc-eq-011), [`CC-EQ-022`](../formulation/cc/cc.md#cc-eq-022), [`CC-EQ-029`](../formulation/cc/cc.md#cc-eq-029), [`CC-EQ-036`](../formulation/cc/cc.md#cc-eq-036) | None new | [CC checks](../design/regression-harness.md#cc-checks) | [`cc_checks.py`](../../tools/mahoqc_regression/cc_checks.py), [`compare-cc.py`](../../tools/blackbox/compare-cc.py) | [Cases](../../regressions/M000009/README.md), [`test_regression_tools.py`](../../tests/test_regression_tools.py) | [Record](../verification/cc.md#record-part-g) | Implemented (part G), reviewed and judged; [corrections](../verification/cc.md#record-part-g-fixes) |

2026-12-24: AI-assisted documentation only (Pi, Claude Opus 5.6), from the owner decisions of 2026-12-17 and 2026-12-24, the readings
listed in the [M9 notes](../notes/cc/m9-cc-notes.md#sources-consulted), an earlier AI-assisted working draft whose statements were checked again, and the existing MahoQC
equations. The four original papers were not available at that time. No other quantum chemistry program's source code was read, run or
consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work. The
[scratch checks](../notes/cc/m9-cc-notes.md#scratch-checks) lie outside the repository and are not verification evidence.

2026-12-24, same day: the documents were reviewed by a separate AI agent (Pi, Claude Opus 5.6) and the findings judged by another (Pi, GPT 6.3 Astra); the verdict was
acceptance with changes, not ready for part A as written. The changes were made by a fixer (Pi, Claude Opus 5.6), who derived [`CC-EQ-116`](../derivations/cc/cc.md#cc-eq-116) to [`CC-EQ-123`](../derivations/cc/cc.md#cc-eq-123),
read the pages of MEST marked so in the [notes](../notes/cc/m9-cc-notes.md#sources-consulted) and ran separate scratch checks. At that time the revision had not been rechecked; nothing is implemented, and the
owner has not accepted the documents. No other quantum chemistry program's source code was read, run or consulted in the revision.

2026-12-24, second source reading: after the owner had supplied the four papers, a separate AI reader (Pi, GPT 6.3 Astra; not a human) compared them and selected sections of MEST with the
documents on page images ([scope](../notes/cc/m9-cc-notes.md#sources-consulted), [result](../notes/cc/m9-cc-notes.md#paper-comparison)). The comparison records the component differences, the dual forms of
the solve in orbitals that are not semicanonical, and the frozen-core convention. A fixer (Pi, Claude Opus 5.6) opened the pages concerned, checked the two printed differences in exact arithmetic
outside the repository and entered the comparison. No equation, coefficient or ID changed. This is evidence of source fidelity only; mathematical and implementation checks remain separate. The program listing in Purvis and Bartlett was
not read, and no other quantum chemistry program's source code was read, run or consulted.

2026-12-24, further papers: the owner supplied eight more. The same AI reader (Pi, GPT 6.3 Astra) compared six of them with the documents on page images: [Stanton et al.](../references/bibliography.md#stanton-1991), [Scuseria, Janssen and Schaefer](../references/bibliography.md#scuseria-1988), [Rittby and Bartlett](../references/bibliography.md#rittby-1988),
[Scuseria, Lee and Schaefer](../references/bibliography.md#scuseria-1986), [Rendell, Lee and Komornicki](../references/bibliography.md#rendell-1991) and [Lee and Taylor](../references/bibliography.md#lee-taylor-1989) ([result](../notes/cc/m9-cc-notes.md#paper-comparison)). No existing equation changed. A fixer (Pi, Claude Opus 5.6) opened the pages listed in the [notes](../notes/cc/m9-cc-notes.md#papers), those of
[Jayatilaka and Lee](../references/bibliography.md#jayatilaka-1993) and [Bauschlicher and Taylor](../references/bibliography.md#bauschlicher-taylor-1986) included, added [`CC-EQ-036`](../formulation/cc/cc.md#cc-eq-036) and entered the [published CH2 energies](../verification/cc.md#published-ch2). Another AI agent (Claude) had reproduced these energies in a scratch calculation outside the repository.
No program listing was read, and no other quantum chemistry program's source code was read, run or consulted.

2026-12-24, core of ROHF: the owner decided that the semicanonical step precedes the freezing and that the core is taken for each spin, as [Watts, Gauss and Bartlett](../references/bibliography.md#watts-1993) (p. 8726) report for their own ROHF calculations and as M6 does for UHF. The paper gives no general rule and compares no programs; the choice of the lowest orbitals by number and the tests of gap and symmetry are MahoQC's. A fixer (Pi, Claude Opus 5.6) changed the text around [`CC-EQ-025`](../formulation/cc/cc.md#cc-eq-025) and [`CC-EQ-027`](../formulation/cc/cc.md#cc-eq-027), the derivation,
the [design](../design/cc.md#reference) and the [plan](../verification/cc.md#mutations), and checked the folded equations with two different cores in exact arithmetic [outside the repository](../notes/cc/m9-cc-notes.md#scratch-checks). No displayed equation and no ID changed. No other quantum chemistry program's source code was read, run or consulted.

2026-12-24, recheck: the AI judge (Pi, GPT 6.3 Astra) checked the revised documents; it found no wrong coefficient and asked for corrections. A fixer (Pi, Claude Opus 5.6) entered them. In displayed equations the two spin sums of [`CC-EQ-016`](../formulation/cc/cc.md#cc-eq-016) are
now separate and [`CC-EQ-120`](../derivations/cc/cc.md#cc-eq-120) shows its factor $\lambda$; no ID changed. The frozen-core constants were checked in exact arithmetic [outside the repository](../notes/cc/m9-cc-notes.md#scratch-checks). The corrections themselves have not been rechecked. No other quantum chemistry program's source code was read, run or consulted.

2026-12-24, part A, first step: Pi, Claude Opus 5.6 extracted the [neutral interfaces](../design/cc.md#neutral-interfaces) from the existing MahoQC code of M3 and M6, wrote their tests and compared the program outputs with the previous commit
([record](../verification/cc.md#record-part-a-first-step)). Reviewed and judged [later](#cc-part-a-fixes). No equation, limit or reference value changed and no new literature was used. No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

2026-12-24, part A, module and backends: Pi, Claude Opus 5.6 wrote the module `cc` with [amplitudes](../design/cc.md#amplitudes), [interface](../design/cc.md#contraction-interface) and AO backend, and the dense backend and tests, from the accepted formulation and design
([record](../verification/cc.md#record-part-a-module)). Reviewed and judged [later](#cc-part-a-fixes). No equation changed and no new literature was used. No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

2026-12-24, part A, verifier: Pi, Claude Opus 5.6 wrote [`cc-oracle.py`](../../tools/reference/cc-oracle.py) from the definitions [`CC-EQ-001`](../formulation/cc/cc.md#cc-eq-001)–[`CC-EQ-003`](../formulation/cc/cc.md#cc-eq-003), [`CC-EQ-030`](../formulation/cc/cc.md#cc-eq-030) and [`CC-EQ-112`](../derivations/cc/cc.md#cc-eq-112), the fixture [`cc-fixture.txt`](../../modules/cc/tests/data/cc-fixture.txt) and [`verify_cc.py`](../../tools/symbolic/verify_cc.py) from the formulation and the derivation. The same model wrote the revised documents, the C++ module and both programs, so the independence is one of method and not of author. Results are in the [record](../verification/cc.md#record-part-a-verifier). Reviewed and judged [later](#cc-part-a-fixes). No other quantum chemistry program's source code was read, run or consulted.

<a id="cc-part-a-fixes"></a>
2026-12-24, part A, review and corrections: reviewers Pi, Claude Opus 5.6; judge Pi, GPT 6.3 Astra; corrections Pi, Claude Opus 5.6 ([record](../verification/cc.md#record-part-a-fixes)). The corrected closed-shell cases, the new complex case and the [triple worked out by hand](../verification/cc.md#one-triple) follow from
[`CC-EQ-030`](../formulation/cc/cc.md#cc-eq-030) and [`CC-EQ-112`](../derivations/cc/cc.md#cc-eq-112); the expected texts of the rank decision are those of the MahoQC code before the extraction. No equation, limit or production result changed and no new literature was used. Implementers, reviewers and fixer are the same model; only the judge is another one.
The corrections were not reviewed again. No other quantum chemistry program's source code was read, run or consulted for the corrections; nothing was copied or translated; no relevant prior source exposure was identified in this work.

2026-12-25, part B, first step: Pi, Claude Opus 5.6 wrote the [residual and energy in spin blocks](../design/cc.md#residual) and the [memory plan](../design/cc.md#memory) from the accepted formulation and design, with their tests ([record](../verification/cc.md#record-part-b-first-step)). Reviewed and judged [later](#cc-part-b-fixes). No equation, plan number or fixture value changed and no new literature was used. The same model wrote the verifier, so the independence is one of method and not of author.
No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

2026-12-25, part B, second step: Pi, Claude Opus 5.6 wrote the [solver](../design/cc.md#solver) with its DIIS and the RHF and UHF [references](../design/cc.md#reference) from the accepted formulation and design, with their tests and measurements ([record](../verification/cc.md#record-part-b-second-step)). Reviewed and judged [later](#cc-part-b-fixes). No equation, limit, default or fixture value changed and no new literature was used. The published water energies are those already recorded in the verification plan.
The full CI roots come from the `ci` library and from the verifier, both written with AI assistance. No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

<a id="cc-part-b-fixes"></a>
2026-12-25, part B, review and corrections: reviewers Pi, Claude Opus 5.6; judge Pi, GPT 6.3 Astra; corrections Pi, Claude Opus 5.6 ([record](../verification/cc.md#record-part-b-fixes)). Corrected were checks of shapes, of the SCF handover and of the gap limit, their order, and the trace of the solver, all from the accepted [design](../design/cc.md#reference); added were tests, among them the [comparison of the converged H3](../../modules/cc/tests/check_converged_oracle.py) with the verifier.
No equation, limit, default, plan number, fixture value or result of valid data changed and no new literature was used. Implementers, reviewers and fixer are the same model; only the judge is another one. The corrections were not reviewed again. No other quantum chemistry program's source code was read, run or consulted for the corrections; nothing was copied or translated; no relevant prior source exposure was identified in this work.

2026-12-25, part C: Pi, Claude Opus 5.6 wrote the [closed-shell residual](../design/cc.md#closed-shell-residual) ([`CC-EQ-018`](../formulation/cc/cc.md#cc-eq-018)–[`CC-EQ-021`](../formulation/cc/cc.md#cc-eq-021)), its form of the solver ([`CC-EQ-022`](../formulation/cc/cc.md#cc-eq-022)) and [`t1_diagnostic`](../design/cc.md#t1-diagnostic) ([`CC-EQ-036`](../formulation/cc/cc.md#cc-eq-036)) from the accepted formulation and design, with their tests ([record](../verification/cc.md#record-part-c)). Reviewed and judged [later](#cc-part-c-fixes). No equation, limit, plan number or fixture value changed and no new literature was used.
The same model wrote the verifier and the spin blocks used for comparison, so the independence is one of method and not of author. No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

<a id="cc-part-c-fixes"></a>
2026-12-25, corrections of part C: a separate AI agent (Pi, Claude Opus 5.6) reviewed the part, another (Pi, GPT 6.3 Astra) judged the findings, and a fixer (Pi, Claude Opus 5.6) entered the corrections ([record](../verification/cc.md#record-part-c-fixes)). Implementer, reviewer and fixer are the same model. The corrections themselves have not been reviewed again.
The owner decided on the same day that the default of `max_iterations` is 300 for MPFR and 100 for the other types; the [design](../design/cc.md#solver) was changed before the [code](../../modules/cc/include/mahoqc/cc/solver.hpp). No equation, threshold, plan number or fixture value changed and no new literature was used. No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

2026-12-25, part D: Pi, Claude Opus 5.6 wrote the ROHF [reference](../design/cc.md#reference) with the semicanonical step ([`CC-EQ-026`](../formulation/cc/cc.md#cc-eq-026), [`CC-EQ-027`](../formulation/cc/cc.md#cc-eq-027)), the frozen core ([`CC-EQ-006`](../formulation/cc/cc.md#cc-eq-006), [`CC-EQ-025`](../formulation/cc/cc.md#cc-eq-025)) and the [check of forbidden amplitudes](../design/cc.md#symmetry) from the accepted formulation and design, with their tests ([record](../verification/cc.md#record-part-d)). Reviewed and judged [later](#cc-part-d-fixes).
The basis and geometries of CH2 in the test were typed from table I of [Bauschlicher and Taylor (1986)](../references/bibliography.md#bauschlicher-taylor-1986) and compared with the page image; the published energies are those already in the verification plan. No equation, limit, default or fixture value changed and no other literature was used. The same model wrote the verifier and the module, so the independence is one of method and not of author.
No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

<a id="cc-part-d-fixes"></a>
2026-12-25, corrections of part D: a separate AI agent (Pi, Claude Opus 5.6) reviewed the part, another (Pi, GPT 6.3 Astra) judged the findings, and a fixer (Pi, Claude Opus 5.6) entered the corrections ([record](../verification/cc.md#record-part-d-fixes)). Implementer, reviewer and fixer are the same model. The corrections themselves have not been reviewed again.
They make arguments of the [reference](../design/cc.md#reference-part-d) explicit, test the structure of [labels](../design/scf.md) and the arguments of the [check of forbidden amplitudes](../design/cc.md#symmetry), and add tests. The C3 model of the tests was made up for its symmetry and is not taken from a source. No equation, limit, default or fixture value changed and no new literature was used. No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

2026-12-25, part E: Pi, Claude Opus 5.6 wrote the [triples correction](../design/cc.md#triples) in spin blocks ([`CC-EQ-028`](../formulation/cc/cc.md#cc-eq-028), [`CC-EQ-031`](../formulation/cc/cc.md#cc-eq-031), [`CC-EQ-032`](../formulation/cc/cc.md#cc-eq-032)) and for the closed shell ([`CC-EQ-033`](../formulation/cc/cc.md#cc-eq-033), [`CC-EQ-034`](../formulation/cc/cc.md#cc-eq-034)) with its memory plan, from the accepted formulation and design, with their tests and measurements ([record](../verification/cc.md#record-part-e)).
The published energies of CH2 are those already in the verification plan. No equation, limit, plan number, default or fixture value changed and no new literature was used. The same model wrote the verifier, the module and the tests, so the independence is one of method and not of author. No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

2026-12-25, corrections of part E: a separate AI agent (Pi, GPT 6.3 Astra) reviewed the part, another (Pi, Claude Opus 5.6) judged the findings, and a fixer (Pi, Claude Opus 5.6) entered the corrections ([record](../verification/cc.md#record-part-e-fixes)). Implementer, judge and fixer are the same model. The corrections themselves have not been reviewed again.
They make CCSD(T) [one public call](../design/cc.md#triples-interface) in the accepted order of failures, restrict the test of the denominators to the triples that are summed, and add tests. No equation, sum, plan number, limit, default or fixture value changed and no new literature was used. No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

<a id="cc-part-f"></a>
2026-12-25, part F: Pi, Claude Opus 5.6 wrote the executable [`mahoqc-cc`](../../apps/cc/main.cpp) from the accepted [contract](../design/cc.md#executable-contract), its [manual page](../manual/mahoqc-cc.md), the summary of the amplitudes with the two parts of [`CC-EQ-022`](../formulation/cc/cc.md#cc-eq-022) in [`diagnostics.cpp`](../../modules/cc/src/diagnostics.cpp), and [`--version`](../design/runtime-model.md#version-option) for every executable, with their tests ([record](../verification/cc.md#record-part-f)).
The SCF driver, the reader and the writer of the documents are those of the earlier milestones. The narrow exception from JSON-only output is an owner decision of 2026-12-24. No equation, limit, plan number, threshold or default changed and no new literature was used. No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

2026-12-25, corrections of part F: a separate AI agent (Pi, GPT 6.3 Astra) reviewed the part, another (Pi, Claude Opus 5.6) judged the findings, and a fixer (Pi, Claude Opus 5.6) entered the corrections ([record](../verification/cc.md#record-part-f-fixes)). Implementer, judge and fixer are the same model. The corrections themselves have not been reviewed again.
They make the tests stricter and correct the documents. No production code changed except one comment; no equation, limit, plan number, threshold or default changed and no new literature was used. No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

<a id="cc-part-g"></a>
2026-12-25, part G: Pi, Claude Opus 5.6 wrote the [regression cases](../../regressions/M000009/README.md) with their [checks](../../tools/mahoqc_regression/cc_checks.py), the [samples](../../samples/M000009/README.md) and the [external comparison](../../tools/blackbox/compare-cc.py), made the [calibrations](../verification/cc.md#binary32-residual) and read the manual again ([record](../verification/cc.md#record-part-g)).
The self references come from the committed programs of `2304e03`; the external references are the published values of [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest), [Watts, Gauss and Bartlett](../references/bibliography.md#watts-1993) and [Bauschlicher and Taylor](../references/bibliography.md#bauschlicher-taylor-1986) already recorded in the [plan](../verification/cc.md#published-values). The checks rest on [`CC-EQ-011`](../formulation/cc/cc.md#cc-eq-011), [`CC-EQ-022`](../formulation/cc/cc.md#cc-eq-022), [`CC-EQ-029`](../formulation/cc/cc.md#cc-eq-029) and [`CC-EQ-036`](../formulation/cc/cc.md#cc-eq-036) and the accepted design.
No equation, limit, plan number, threshold or default changed and no new literature was used. Of PySCF only the published documentation was read and the documented interface called. No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

2026-12-25, corrections of part G: a separate AI agent (Pi, GPT 6.3 Astra) reviewed the part, another (Pi, Claude Opus 5.6) judged the findings, and a fixer (Pi, Claude Opus 5.6) entered the corrections ([record](../verification/cc.md#record-part-g-fixes)). Implementer, judge and fixer are the same model. The corrections themselves have not been reviewed again.
They make the checks and the guards of the external comparison stricter, give Li in binary32 one tolerance for each observable, estimated from [`CC-EQ-115`](../derivations/cc/cc.md#cc-eq-115), and correct the documents. No production code, equation, limit, plan number, threshold, default, self reference or external value changed and no new literature was used. No other quantum chemistry program's source code was read, run beyond the documented interface, or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

2026-12-26, after part G: Pi, Claude Opus 5.6 removed the cache of ranks from the [check of forbidden amplitudes](../design/cc.md#symmetry), whose size grew with the fourth power of the number of species, and added a test ([record](../verification/cc.md#rank-cache)). A separate AI agent (Pi, GPT 6.3 Astra) reviewed the change, another (Pi, Claude Opus 5.6) judged the findings, and a fixer (Pi, Claude Opus 5.6) entered the corrections, so that it is implemented, reviewed and judged. Implementer, judge and fixer are the same model. The corrections concern only the test and the record; they have not been reviewed again. The check now asks the rank decision of [`MP2-EQ-008`](../formulation/mp2/mp2.md#mp2-eq-008) in `posthf` directly.
No equation, limit, plan number, threshold, default, message or reference changed and no new literature was used. In implementation, review and correction no other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work. The report of the judge names no such source, but makes no explicit statement on it.

2026-12-26, default of `cc_residual`: Pi, Claude Opus 5.6 implemented the [owner's decision](../design/cc.md#default-cc-residual), $\max(8e^{3/4},32\,e\,n)$ hartree with $n$ retained spatial orbitals, in [`default_residual`](../../modules/cc/include/mahoqc/cc/solver.hpp) and [`mahoqc-cc`](../../apps/cc/input.hpp), with tests, measurements and the budgets of a regression case in binary32 ([record](../verification/cc.md#residual-default)). A separate AI agent (Pi, GPT 6.3 Astra) reviewed the change, another (Pi, Claude Opus 5.6) judged the findings, and a fixer (Pi, Claude Opus 5.6) entered the [corrections](../verification/cc.md#residual-default-fixes), so that it is implemented, reviewed and judged. Implementer, judge and fixer are the same model. The corrections concern only tests, comments and text; they have not been reviewed again.
The factor 32 rests on MahoQC's own [measurements](../verification/cc.md#binary32-residual), not on a source or another program; the budgets are estimated from [`CC-EQ-115`](../derivations/cc/cc.md#cc-eq-115). Results of successful calculations change in binary32 with 14 or more orbitals only. In every type an error before the end of the SCF now leaves out the default of `cc_residual`. No equation, limit, plan number, other threshold or existing reference changed and no new literature was used. In implementation, review, judgement and correction no other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

2026-12-26, source reading at closure: an AI reader (Pi, GPT 6.3 Astra), not a human reader, compared page images of [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest) and the twelve papers of M9 with the documents and the literature cases of `8e8f55d` ([result and limits](../verification/cc.md#source-fidelity)). It sampled the earlier equation comparisons and found no reason to change an equation or a reference value; the stopping rule and the budgets of the regression cases are choices of MahoQC. It asked for changes of citations and of the scope of statements, which Pi, Claude Opus 5.6 entered without opening the pages.
This is evidence of source fidelity only, not a rerun of calculations and not a human review. The reader looked at selected constants in tests of MahoQC, but did not assess the implementation, and searched no network. No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

2026-12-26, closure: the whole suites were run by Claude Code; Pi, Claude Opus 5.6 ran the commands of the installation page and wrote the [closure record](../verification/cc.md#closure-run) and the status texts. A separate AI agent (Pi, GPT 6.3 Astra) reviewed the record and these texts, and another (Pi, Claude Opus 5.6) judged the findings and entered the corrections. Implementer, judge and fixer are the same model; the corrections have not been reviewed again. Only documents changed. No equation, code, test, reference value, default or limit changed and no other new literature was used. No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

<a id="metric-step"></a>
## Metric step (between M9 and M10)

| Topic | Source references | Notes | Derivation | Normative equations | Symbolic verification | Design | Implementation | Tests | Verification | Status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Rounding errors, correction and limits of the retained frame; actions in it | [Higham (2002)](../references/bibliography.md#higham-2002), [Ogita, Rump and Oishi (2005)](../references/bibliography.md#ogita-rump-oishi-2005), [Parlett (1998)](../references/bibliography.md#parlett-1998), [Björck and Bowie (1971)](../references/bibliography.md#bjorck-bowie-1971) (comparison); the limits are choices of MahoQC | [Notes](../notes/scf/m3-scf-notes.md#metric-step), [symbols](../formulation/notation.md#metric-notation) | [`SCF-EQ-103`](../derivations/scf/hartree-fock.md#scf-eq-103)–[`SCF-EQ-113`](../derivations/scf/hartree-fock.md#scf-eq-113), [`SYM-EQ-111`](../derivations/symmetry/point-groups.md#sym-eq-111)–[`SYM-EQ-114`](../derivations/symmetry/point-groups.md#sym-eq-114) | [`SCF-EQ-006`](../formulation/scf/hartree-fock.md#scf-eq-006) | [`verify_metric.py`](../../tools/symbolic/verify_metric.py) | [Functions and limits](../design/linear-algebra.md#metric-orthonormality), [SCF](../design/scf.md#metric-step), [symmetry](../design/symmetry.md#metric-step), [MP2](../design/mp2.md#metric-step), [CI](../design/ci.md#metric-step), [CC](../design/cc.md#metric-step) | [`metric.hpp`](../../modules/linalg/include/mahoqc/linalg/metric.hpp), [`metric.cpp`](../../modules/linalg/src/metric.cpp); [`scf.cpp`](../../modules/scf/src/scf.cpp), [`blocked.hpp`](../../modules/scf/src/blocked.hpp), [`corrected_frame.hpp`](../../modules/scf/src/corrected_frame.hpp); [`adapt.cpp`](../../modules/symmetry/src/adapt.cpp), [`certificate.hpp`](../../modules/symmetry/src/certificate.hpp); [`slices.cpp`](../../modules/posthf/src/slices.cpp), [`reference.cpp`](../../modules/posthf/src/reference.cpp); [CI](../../modules/ci/src/reference.hpp), [CC](../../modules/cc/src/scf_reference.cpp); handover in [`scf_symmetry.hpp`](../../apps/common/scf_symmetry.hpp) and [`blocked_frame.hpp`](../../modules/scf_gradient/src/blocked_frame.hpp) | [`linalg`](../../modules/linalg/tests/test_metric.cpp), [SCF](../../modules/scf/tests/test_scf.cpp), [symmetry](../../modules/symmetry/tests/test_species.cpp), [driver](../../apps/common/tests/test_scf_symmetry.cpp), and those the [record](../verification/scf.md#metric-results) names; [regression cases](../verification/scf.md#metric-cases) | [Plan](../verification/scf.md#metric-step), [results](../verification/scf.md#metric-results) | Documents and code reviewed and judged by AI agents |

2026-12-26, part 1: Pi, Claude Opus 5.6 read the sections of the four sources named in the [notes](../notes/scf/m3-scf-notes.md#metric-sources), wrote notes, derivation, formulation, design and verification plan, and the symbolic program.
This is a reading by an AI, not by a human. Only the mathematics of the sources was used; no listing, pseudocode, table or sentence was copied. The two limits are owner decisions of 2026-12-26 and rest on measurements of a trial program by AI agents that is not part of the repository; it preceded these documents, is no source of an equation, is no evidence of verification, and does not replace the code and the records of the next part.
The same day Pi, GPT 6.3 Astra reviewed the documents, read the cited pages independently and repeated the algebra; Pi, Claude Opus 5.6, the model of the implementer, judged the findings and entered the corrections, which have not been reviewed again.
No production code changed. No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

2026-12-26, part 2: Pi, Claude Opus 5.6 implemented the design in the modules named above, with tests, measurements, mutations, manual pages and records. The starting point was the trial program of part 1, MahoQC's own earlier work, changed where the design differs: the invariance limit is the product of spacing and condition number alone and each test takes the maximum, the update of the correction is formed first and subtracted once,
the species test of a restart keeps its limit, and the tests of the returned transform include linear molecules and atoms. No equation, budget, limit, convergence threshold or stored reference changed, and no new literature was used.
The same day Pi, GPT 6.3 Astra reviewed code, tests and records and repeated part of the measurements; Pi, Claude Opus 5.6, the model of the implementer, judged the findings and entered the corrections: the branch distances of the comparison computed as the plan defines them, two statements of the record about causes,
the message of the cutoff test, the order of two tests of generators, and private stages with tests of their own. These corrections have not been reviewed again. No number in the output of any program changed by them.
No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

2026-12-26, part 3: Pi, Claude Opus 5.6 added six [regression cases](../verification/scf.md#metric-cases) with three constructed geometries, references from a clean build of `da785da`, the measurements and the records. The tolerances are the budgets of part 1 for equal types or those of the neighbouring cases, for energies the stricter of the two. No code, equation, budget, limit or existing reference changed, and no new literature was used.
The same day Pi, GPT 6.3 Astra reviewed the part, reproduced all references bit for bit, computed the four H atoms with a program of its own and compared six H with PySCF; Pi, Claude Opus 5.6, the model of the implementer, judged the findings and entered the corrections:
the budget between types removed from the tolerances of the four H atoms, symmetry on and off compared at the projected geometry, the cause of the lost digits of excited roots, and the cases in the lists of required tests of the CI. These corrections had not been reviewed again at the end of part 3; part 4 read them again.
PySCF was run as a black box through the interface that the [earlier records](../verification/cc.md#external-cc) describe. No other quantum chemistry program's source code was read or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

2026-12-26, part 4: Pi, Claude Opus 5.6 read the manual and the texts of the step again as a whole, ran the commands and examples of the manual and butadiyne with programs of `444a368`, corrected printed digits, messages and statements, and wrote the [closure record](../verification/scf.md#metric-closure). Of the corrections of part 3 it checked the tolerances against the budgets with a program of its own, evaluated the logs of the kernels and mutations again, subtracted the outputs with symmetry on and off again and repeated the calculation of the excited roots with the program of the reviewer; all agree with the record, with one gap filled in the table of detected changes. No code, equation, budget, limit, tolerance or reference changed, and no new literature was used.
The same day Pi, GPT 6.3 Astra reviewed the texts and ran the changed examples again; Pi, Claude Opus 5.6, the model of the implementer, judged the findings and entered the corrections, which have not been reviewed again. None of this is a review or acceptance by a human.
No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

<a id="mp2-gradients-m10"></a>
## MP2 gradients (M10)

| Topic | Source references | Notes | Derivation | Normative equations | Symbolic verification | Design | Implementation | Tests | Verification | Status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ROHF second-order energy (part A0) | [Lauderdale et al. (1991)](../references/bibliography.md#lauderdale-1991) (3)–(8), [(1992)](../references/bibliography.md#lauderdale-1992) (14)–(31), [Knowles et al.](../references/bibliography.md#knowles-1991) (6)–(16), [Gauss, Stanton and Bartlett](../references/bibliography.md#gauss-1992) (1)–(3); [Amos et al.](../references/bibliography.md#amos-1991) (26)–(35) for the distinction; independent derivation | [M10](../notes/mp2/m10-mp2-gradients-notes.md) | [`MP2-EQ-113`](../derivations/mp2/mp2.md#mp2-eq-113)–[`MP2-EQ-121`](../derivations/mp2/mp2.md#mp2-eq-121) | [`MP2-EQ-009`](../formulation/mp2/mp2.md#mp2-eq-009)–[`MP2-EQ-014`](../formulation/mp2/mp2.md#mp2-eq-014) | [MP2-TR-005 to MP2-TR-012](../../tools/symbolic/verify_rohf_mp2.py) | [ROHF branch](../design/mp2.md#rohf-branch) | Step 1: [reference](../../modules/posthf/src/open_shell.cpp), called by [`cc`](../../modules/cc/src/scf_reference.cpp); step 2: [energy](../../modules/posthf/src/energy.cpp), [`mahoqc-mp2`](../../apps/mp2/main.cpp), [record of the reference](../../apps/common/reference_checks.hpp) | Step 1: [`posthf-open-shell`](../../modules/posthf/tests/test_open_shell.cpp), [`cc-reference`](../../modules/cc/tests/test_reference.cpp); step 2: [`mp2-rohf-*`](../../modules/posthf/tests/test_rohf.cpp) with [exact values](../../tools/reference/rohf-mp2-test-values.py), [`cc-rohf-mp2-*`](../../modules/cc/tests/test_rohf_mp2.cpp), [`mp2-executable-rohf`](../../apps/mp2/tests/test_mp2.py) | [Plan](../verification/mp2.md#rohf-plan), [step 1](../verification/mp2.md#rohf-step-1-results), [step 2](../verification/mp2.md#rohf-step-2-results) | Proposed 2026-12-26; reviewed and judged by AI agents; acceptance by the owner open; step 1 implemented 2026-12-27, reviewed and judged by AI agents; step 2 implemented 2026-12-27, reviewed and judged by AI agents |
| Unrelaxed MP2 densities (part A) | [Frisch et al.](../references/bibliography.md#frisch-1990) (3)–(9), (12)–(14), [Salter et al.](../references/bibliography.md#salter-1987) (11), [Handy et al.](../references/bibliography.md#handy-1985) (9)–(14), [Trucks et al.](../references/bibliography.md#trucks-1988) (6)–(11a), [Jørgensen and Helgaker](../references/bibliography.md#jorgensen-helgaker-1988) (54)–(74); independent derivation | [M10](../notes/mp2/m10-mp2-gradients-notes.md#gradient-sources) | [`MPG-EQ-101`](../derivations/mp2/mp2-densities.md#mpg-eq-101)–[`MPG-EQ-107`](../derivations/mp2/mp2-densities.md#mpg-eq-107) | [`MPG-EQ-001`](../formulation/mp2/mp2-densities.md#mpg-eq-001)–[`MPG-EQ-010`](../formulation/mp2/mp2-densities.md#mpg-eq-010) | [MPG-TR-001 to MPG-TR-008](../../tools/symbolic/verify_mp2_densities.py) | [Reference and densities](../design/mp2-gradients.md) | [Common reference](../../modules/posthf/src/spin_reference.cpp), called by [`mp2`](../../modules/posthf/src/energy.cpp); [densities](../../modules/posthf/src/densities.cpp) | [`mp2-densities-*`](../../modules/posthf/tests/test_densities.cpp) with the [verifier](../../tools/reference/mp2-gradient-oracle.py), [`mp2-density-memory`](../../modules/posthf/tests/test_density_memory.cpp), [molecules](../../modules/cc/tests/test_mp2_densities.cpp) | [Plan and verifier](../verification/mp2-gradients.md), [results](../verification/mp2-gradients.md#part-a-results) | Proposed 2026-12-26, implemented 2026-12-27; documents, verifier and code reviewed and judged by AI agents; acceptance by the owner open |
| Orbital response, relaxed and energy-weighted density, RHF and UHF (part B) | [Handy and Schaefer](../references/bibliography.md#handy-schaefer-1984), [Helgaker and Jørgensen](../references/bibliography.md#helgaker-jorgensen-1989) (16)–(34), [Koch et al.](../references/bibliography.md#koch-1990) (24)–(28), [Rice et al.](../references/bibliography.md#rice-1986) (2.20)–(2.28) and those of part A; independent derivation | [M10](../notes/mp2/m10-mp2-gradients-notes.md#gradient-comparison) | [`RSP-EQ-101`](../derivations/gradients/orbital-response.md#rsp-eq-101)–[`RSP-EQ-111`](../derivations/gradients/orbital-response.md#rsp-eq-111) | [`RSP-EQ-001`](../formulation/gradients/orbital-response.md#rsp-eq-001)–[`RSP-EQ-011`](../formulation/gradients/orbital-response.md#rsp-eq-011) | [RSP-TR-001 to RSP-TR-008](../../tools/symbolic/verify_orbital_response.py) | [Response](../design/mp2-gradients.md#response) | [`response_gradient.hpp`](../../modules/response_gradient/include/mahoqc/response_gradient/response_gradient.hpp), [equation](../../modules/response_gradient/src/equation.cpp), [checks and outcomes](../../modules/response_gradient/src/relaxed_densities.cpp); [`scf::two_electron_part`](../../modules/scf/include/mahoqc/scf/scf.hpp) | [`response-*`](../../modules/response_gradient/tests/test_response.cpp) with the [verifier](../../tools/reference/mp2_gradient_response.py), [limits](../../modules/response_gradient/tests/test_response_limits.cpp), [energies](../../modules/response_gradient/tests/test_response_energies.cpp), [molecules](../../modules/response_gradient/tests/test_response_molecules.cpp) | [Plan](../verification/mp2-gradients.md#part-b), [results](../verification/mp2-gradients.md#part-b-results) | Documents proposed 2026-12-26, reviewed and judged by AI agents; [code](#m10-response-code-provenance) 2026-12-27, reviewed and corrected after a judgement by AI agents; acceptance by the owner open |
| Linear solver for symmetric systems (part B) | [Paige and Saunders](../references/bibliography.md#paige-saunders-1975) (2.1)–(7.5); preconditioner and control are ours | [M10](../notes/mp2/m10-mp2-gradients-notes.md#solver-comparison) | [`MNR-EQ-101`](../derivations/linalg/minimum-residuals.md#mnr-eq-101)–[`MNR-EQ-107`](../derivations/linalg/minimum-residuals.md#mnr-eq-107) | [`MNR-EQ-001`](../formulation/linalg/minimum-residuals.md#mnr-eq-001)–[`MNR-EQ-005`](../formulation/linalg/minimum-residuals.md#mnr-eq-005) | [MNR-TR-001 to MNR-TR-006](../../tools/symbolic/verify_minimum_residuals.py) | [Solver](../design/linear-algebra.md#symmetric-solver) | [`symmetric_solver.hpp`](../../modules/linalg/include/mahoqc/linalg/symmetric_solver.hpp), [`symmetric_solver.cpp`](../../modules/linalg/src/symmetric_solver.cpp) | [`test_symmetric_solver.cpp`](../../modules/linalg/tests/test_symmetric_solver.cpp) with the exact steps of [`symmetric-solver-test-values.py`](../../tools/reference/symmetric-solver-test-values.py) | [Plan](../verification/mp2-gradients.md#solver-tests), [results](../verification/linalg.md#solver-results) | Documents proposed 2026-12-26, reviewed and judged by AI agents; [code](#m10-solver-provenance) 2026-12-27, reviewed and judged by AI agents; acceptance by the owner open |
| Orbital response of ROHF (part B2) | [Gauss et al.](../references/bibliography.md#gauss-1991) (1)–(17), [Lauderdale et al. (1992)](../references/bibliography.md#lauderdale-1992) (35)–(44), [Watts et al.](../references/bibliography.md#watts-1993) (51)–(70) for comparison; frozen core, projection and residuals from our derivation alone | [M10](../notes/mp2/m10-mp2-gradients-notes.md#rohf-gradient-comparison) | [`RSP-EQ-112`](../derivations/gradients/rohf-response.md#rsp-eq-112)–[`RSP-EQ-120`](../derivations/gradients/rohf-response.md#rsp-eq-120) | [`RSP-EQ-012`](../formulation/gradients/rohf-response.md#rsp-eq-012)–[`RSP-EQ-019`](../formulation/gradients/rohf-response.md#rsp-eq-019) | [RSP-TR-009 to RSP-TR-017](../../tools/symbolic/verify_rohf_response.py) | [Response of ROHF](../design/mp2-gradients.md#rohf-response) | Same interface as part B; [common rotations and preconditioner](../../modules/response_gradient/src/common_rotations.cpp), [equation](../../modules/response_gradient/src/equation.cpp), [checks](../../modules/response_gradient/src/relaxed_densities.cpp) | [`rohf-response-*`](../../modules/response_gradient/tests/test_rohf_response.cpp) with the [verifier](../../tools/reference/mp2_gradient_rohf.py), [limits](../../modules/response_gradient/tests/test_rohf_limits.cpp), [energies](../../modules/response_gradient/tests/test_response_energies.cpp), [molecules](../../modules/response_gradient/tests/test_rohf_molecules.cpp) | [Plan](../verification/mp2-gradients.md#part-b2), [results](../verification/mp2-gradients.md#part-b2-results) | Documents proposed 2026-12-27, reviewed and judged by AI agents; [code](#m10-rohf-response-code-provenance) 2026-12-28, reviewed and judged by AI agents; acceptance by the owner open |
| Contraction and gradient (part C) | [Rice and Amos](../references/bibliography.md#rice-amos-1985) (1)–(11), [Frisch et al.](../references/bibliography.md#frisch-1990) (4)–(7) for comparison; independent derivation | [M10](../notes/mp2/m10-mp2-gradients-notes.md#contraction-comparison) | [`RSP-EQ-121`](../derivations/gradients/correlated-gradients.md#rsp-eq-121)–[`RSP-EQ-125`](../derivations/gradients/correlated-gradients.md#rsp-eq-125) | [`RSP-EQ-020`](../formulation/gradients/correlated-gradients.md#rsp-eq-020)–[`RSP-EQ-027`](../formulation/gradients/correlated-gradients.md#rsp-eq-027) | [RSP-TR-018 to RSP-TR-023](../../tools/symbolic/verify_correlated_gradient.py) | [Contraction](../design/mp2-gradients.md#contraction) | [Loop](../../modules/scf_gradient/src/scf_gradient.cpp) with its [interface](../../modules/scf_gradient/include/mahoqc/scf_gradient/correlated_gradient.hpp), [weight for one pair of shells](../../modules/posthf/src/pair_density.cpp), [common function](../../apps/common/mp2_gradient.hpp) | [Fixture](../../modules/scf_gradient/tests/test_correlated_gradient.cpp) with the [verifier](../../tools/reference/mp2_gradient_contraction.py), [kernels and limits](../../modules/scf_gradient/tests/test_correlated_kernels.cpp), [memory](../../modules/scf_gradient/tests/test_contraction_memory.cpp), [pair density](../../modules/posthf/tests/test_pair_density.cpp), [molecules](../../apps/common/tests/test_mp2_gradient.cpp), [energy differences](../../apps/common/tests/test_mp2_gradient_slopes.cpp), [calibration](../../apps/common/tests/measure_mp2_gradient.cpp) with its [tool](../../tools/reference/gradient-calibration.py) | [Plan](../verification/mp2-gradients.md#part-c), [verifier](../verification/mp2-gradients.md#oracle-c), results of [step 1](../verification/mp2-gradients.md#part-c-results) and [step 2](../verification/mp2-gradients.md#part-c-step-2) | Documents proposed 2026-12-27, [verifier](#m10-contraction-verifier-provenance) 2026-12-28, both reviewed and judged by AI agents; [code of step 1](#m10-contraction-code-provenance) 2026-12-28, reviewed and judged by AI agents; [evidence of step 2](#m10-contraction-evidence-provenance) 2026-12-28, reviewed and judged by AI agents; acceptance by the owner open |
| Density matrices of the second-order energy, `mahoqc-mp2-gradient` (part D) | [Trucks et al.](../references/bibliography.md#trucks-1988) (5)–(8), [Helgaker, Jørgensen and Olsen](../references/bibliography.md#helgaker-jorgensen-olsen-mest) (13.5.10)–(13.5.19), [Frisch et al.](../references/bibliography.md#frisch-1990) (4)–(9) for comparison; independent derivation | [M10](../notes/mp2/m10-mp2-gradients-notes.md#density-matrix-comparison) | [`MPG-EQ-108`](../derivations/mp2/mp2-density-matrices.md#mpg-eq-108)–[`MPG-EQ-113`](../derivations/mp2/mp2-density-matrices.md#mpg-eq-113) | [`MPG-EQ-011`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-011)–[`MPG-EQ-020`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-020) | [MPG-TR-009 to MPG-TR-016](../../tools/symbolic/verify_mp2_density_matrices.py) | [Density matrices](../design/mp2-gradients.md#density-matrices), [program](../design/mp2-gradients.md#mp2-gradient-program) | [`density_matrices.hpp`](../../modules/posthf/include/mahoqc/posthf/density_matrices.hpp), [source](../../modules/posthf/src/density_matrices.cpp), [common function](../../apps/common/mp2_gradient.hpp); the program is planned | [Fixture, limits, files, singular response](../../modules/posthf/tests/test_density_matrices.cpp), [memory](../../modules/posthf/tests/test_density_memory.cpp), [operators](../../apps/common/tests/test_mp2_density_operators.cpp); [verifier](../../tools/reference/mp2_gradient_matrices.py) with its [fixture](../../modules/posthf/tests/data/mp2-density-matrices.json) | [Plan](../verification/mp2-gradients.md#part-d), [verifier](../verification/mp2-gradients.md#oracle-d), [results of step 1](../verification/mp2-gradients.md#part-d-results) | Proposed 2026-12-27; [verifier](#m10-density-matrices-verifier-provenance) 2026-12-28; both reviewed and judged by AI agents. [Library code](#m10-density-matrices-code-provenance) 2026-12-29, not reviewed yet; acceptance by the owner open |
| Correlated energies and gradients along a path (part E) | None for the equations; [Helgaker and Jørgensen](../references/bibliography.md#helgaker-jorgensen-1989), p. 115, for the order of the error; independent derivation | [M10](../notes/mp2/m10-mp2-gradients-notes.md#path-notes) | [`PTH-EQ-101`](../derivations/gradients/correlated-paths.md#pth-eq-101)–[`PTH-EQ-105`](../derivations/gradients/correlated-paths.md#pth-eq-105) | [`PTH-EQ-001`](../formulation/gradients/correlated-paths.md#pth-eq-001)–[`PTH-EQ-006`](../formulation/gradients/correlated-paths.md#pth-eq-006) | [PTH-TR-001 to PTH-TR-005](../../tools/symbolic/verify_correlated_paths.py) | [Optimization and frequencies](../design/mp2-gradients.md#paths) | Planned | Planned | [Plan](../verification/mp2-gradients.md#part-e) | Proposed 2026-12-27; reviewed and judged by AI agents; acceptance by the owner open |

2026-12-26, documents of part A0: Pi, Claude Opus 5.6 wrote the documents and the symbolic program from the owner decisions, the pages listed in the [notes](../notes/mp2/m10-mp2-gradients-notes.md#rohf-sources), earlier AI-assisted working material whose statements were checked again, and the existing equations of M3, M6 and M9.
The papers were read before the derivation was written; it starts from the normal-ordered Hamiltonian and was compared with them afterwards. No sentence, table, listing or pseudocode was copied.
The same day Pi, GPT 6.3 Astra reviewed the documents. It derived the energy from page images of the papers before it read the draft, compared every equation, and computed NH2 with a program of its own. Pi, Claude Opus 5.6, the model of the drafter, judged the findings in another session and entered the corrections, among them the symmetry of the singles for a conjugate pair of species, the difference between total and correlation energy in [`MP2-EQ-119`](../derivations/mp2/mp2.md#mp2-eq-119), the projection on the active space,
and further checks in the symbolic program. Pi, GPT 6.3 Astra checked the changes against the first draft, including the new symbolic checks, on 2026-12-26; the wording it proposed was entered by Claude Code. No human has read the sources or the derivation. At that time nothing was implemented.

<a id="m10-open-shell-provenance"></a>
**2026-12-27, code of part A0, step 1.** Pi, Claude Opus 5.6 moved the arithmetic of the ROHF reference from `cc` to `posthf` after the [design](../design/mp2.md#open-shell-reference) and wrote the new test. The code is that of MahoQC from [M9, part D](../verification/cc.md#record-part-d); no equation, limit, algorithm or output changed, and no new literature was used. The matrices of the test were worked out from [`CC-EQ-026`](../formulation/cc/cc.md#cc-eq-026) and [`CC-EQ-027`](../formulation/cc/cc.md#cc-eq-027).
No source, docstring, help text or API page of another quantum chemistry program was opened and none was run; nothing was copied or translated. The implementer had read the descriptions of the two events below, which do not reproduce the content seen.
The same day Pi, GPT 6.3 Astra reviewed the step with builds, comparisons and mutations of its own and found no error in the program. Pi, Claude Opus 5.6, the model of the implementer, judged the findings in another session: it corrected the record of the errors, whose program had not printed every value and had named two cases wrongly, wrote down the contract of the scale of the reduction limit and added tests. No production code changed after the review except comments, and no source of another program was opened by either. No human has reviewed the step.

<a id="m10-rohf-energy-provenance"></a>
**2026-12-27, code of part A0, step 2.** Pi, Claude Opus 5.6, in another session than step 1, wrote the ROHF branch of `posthf::mp2` and `mahoqc-mp2`, its tests, the generator of the exact values, the checks of the harness, the manual section and the record from the [design](../design/mp2.md#rohf-energy), the [plan](../verification/mp2.md#rohf-plan) and the equations [`MP2-EQ-009`](../formulation/mp2/mp2.md#mp2-eq-009)–[`MP2-EQ-014`](../formulation/mp2/mp2.md#mp2-eq-014).
No equation, limit or budget of the plan changed, and no new literature was used. The exact values come from the operators on determinants of the [symbolic program](../../tools/symbolic/verify_rohf_mp2.py). PySCF 2.15.1 was run as a black box with the calls that the scripts of the repository already use: total energies only, no traceback. No source, docstring, help text or documentation page of another quantum chemistry program was opened; nothing was copied or translated. The implementer had read the descriptions of the two events below.
The same day Pi, GPT 6.3 Astra reviewed the step with builds, a determinant calculation by hand, mutations and a PySCF run of its own. It found no wrong energy, but a missed budget that no test judged, a difference in the order of refusals, a gap in the tests of the singles and wrong attributions in the mutation table. Pi, Claude Opus 5.6, the model of the implementer, judged the findings in another session, corrected the order and a second difference of the same kind, added tests and corrected the record.
The allowance proposed for the missed budget uses a quantity and the factors of the plan. No source of another program was opened by either. No human has reviewed the step.
On 2026-12-27 the owner accepted this allowance as a [second gate](../verification/mp2.md#rohf-step-2-second-gate) for the three systems that miss the budget, which stays as planned, and the published energy of Li3 as a [long check](../verification/mp2.md#rohf-step-2-published). Pi, Claude Opus 5.6 entered both.
The same day it made `cc` [refuse a scale of the reduction limit that is NaN](../verification/mp2.md#rohf-nan-scale), as the owner had decided. No equation or finite limit changed and no new literature was used. No source, docstring, help text or documentation page of another quantum chemistry program was opened and none was run. This follow-up has not been reviewed.

<a id="m10-page-disclosure"></a>
**Disclosure: a page generated from another program.** On 2026-12-26 the AI drafter read the [API page of the MP2 module of PySCF](https://pyscf.org/pyscf_api_docs/pyscf.mp.html). The address is given for the record only; the page is not to be opened again for MahoQC.

- *What it is.* It is generated from comments in the program and describes, besides the interface, internal functions. The records of [M6](../verification/mp2.md#external-mp2) and [M9](../verification/cc.md#external-cc) name the same page as read.
- *What was seen.* For ROHF, short descriptions of two topics: which blocks are diagonalized, and the expression of the singles. No source link was followed and no source code was seen.
- *When.* After the first version of the symbolic program, with the energy equations and their checks, had been written and run; before the texts were written.
- *Affected texts.* The ROHF parts of [notes](../notes/mp2/m10-mp2-gradients-notes.md), [derivation](../derivations/mp2/mp2.md#rohf), [formulation](../formulation/mp2/mp2.md#rohf), [design](../design/mp2.md#rohf-branch) and [verification plan](../verification/mp2.md#rohf-plan).
- *What was used, according to the drafter.* Names of results and the reference to the paper, for the comparison with PySCF only. The names are no longer in the documents, since only total energies will be compared.
- *Owner decision, 2026-12-26.* The draft may be used if the event is recorded here and an AI that has not seen the page checks equations and design against the papers.
- *Check.* Done the same day by the reviewer named above, who has not seen the page. Independence of derivation and design: **passed**. Both topics follow from the cited papers, with blocks, signs and factors, and no choice was found that needs another program as its source. The check cannot confirm the statements about time and use; they rest on the report of the drafter.
- *Rule from now on.* Only documentation of the user interface of other programs is read, no page that describes internal functions.

<a id="m10-traceback-disclosure"></a>
**Disclosure: source lines in an error message.** The same day a failed call of PySCF 2.15.1 for an ROHF object printed three source lines in a Python traceback. They pass arguments on and contain no formula. They were seen by the second reader of the preparation of the gradients (Pi, GPT 6.3 Astra, another session than the review above), by the judge of that preparation (Pi, Claude Opus 5.6) and by the orchestrating agent (Claude Code), not by the drafter, the reviewer or the judge of these documents.
Nothing was used. The owner decided the same day that the work goes on with this record. Traceback lines are suppressed since then in every script that calls the program.

<a id="m10-gradient-provenance"></a>
**2026-12-26, documents of the gradient, parts A and B.** Pi, Claude Opus 5.6, in another session than those of part A0, wrote the documents and the symbolic programs from the owner decisions, the pages listed in the [notes](../notes/mp2/m10-mp2-gradients-notes.md#gradient-sources), the equations of part A0 and earlier AI-assisted working material on the gradient, which another model had reviewed. Every cited page was opened again.
The equations were checked again by the new exact programs, whose references are determinants, changed orbitals, one response calculation for the coordinate, and least-squares problems. No sentence, table, listing or pseudocode was copied. Several of the papers list steps of a calculation; the [design](../design/mp2-gradients.md#schedule) does not follow them. The drafter opened no source, docstring, help text or API page of another quantum chemistry program and did not run one. It had read the
descriptions of the two events above, which do not reproduce the content seen. Pi, GPT 6.3 Astra reviewed both parts the same day, each in a session of its own. It wrote down its own route before a close reading of the drafts and compared the papers on page images; it found no wrong sign or factor in a displayed equation and no schedule taken from a paper.
Pi, Claude Opus 5.6, the model of the drafter, judged the findings in another session and entered the corrections. Part A: what [`MPG-EQ-005`](../formulation/mp2/mp2-densities.md#mpg-eq-005) does not show, the restriction to doubles for RHF and UHF, transposed blocks in the comparison, working arrays and kept amplitudes, the precision of the planned fixture.
Part B: the condition for a derivative at a singular response matrix, [`RSP-EQ-111`](../derivations/gradients/orbital-response.md#rsp-eq-111) for the antisymmetric part at a residual, the budget of the multipliers, the AO Fock matrix in the interface, the contract of the solver. Both parts: further exact checks. Pi, GPT 6.3 Astra then checked these corrections, confirmed the equations and proposed six changes, in the plan and in two sentences of the design, which Claude Code entered. Pi, GPT 6.3 Astra checked those changes in the joint reading of parts A0 to E on 2026-12-27. No human has read the sources or the derivation. Nothing is implemented.

<a id="m10-densities-code-provenance"></a>
**2026-12-27, code of part A.** Pi, Claude Opus 5.6, in another session than the author of the verifier, wrote the [common reference](../design/mp2-gradients.md#spin-reference), the densities, their tests and the [record](../verification/mp2-gradients.md#part-a-results) from the formulation and the design. Of the verifier it printed the first 140 lines of the version of that time: the header of 81 lines, which states the format, then imports, constants, two helpers for errors, the generator of random integers, the zero and the unit matrix and the first line of the next function. It also read the summary that its author reported, which names the methods, and the numbers of the fixture. No formula or method of the verifier is in the code.
The checks of the reference are those of M6 and part A0, moved. The schedule is that of the design. No paper was opened for the code. The fixture and the code agreed in the first comparison of all 28 models; neither was adapted to the other. The same day Pi, GPT 6.3 Astra reviewed the code, with a model of its own worked out by hand, and found no wrong density or energy, but reported sums that could be infinite, gaps in the tests and inexact records.
Pi, Claude Opus 5.6 judged the findings in a further session and entered the corrections; author and judge are the same model. No source, docstring, help text or API page of another quantum chemistry program was opened by any of them, none was run, and nothing was copied. No human has reviewed the code.

<a id="m10-rohf-response-provenance"></a>
**2026-12-27, documents of part B2.** Pi, Claude Opus 5.6, wrote them and the symbolic program from the owner decisions, the pages listed in the [notes](../notes/mp2/m10-mp2-gradients-notes.md#rohf-gradient-comparison), the equations of parts A0, A and B and earlier AI-assisted working material on the same subject, which another model had reviewed with a derivation of its own. The cited pages were opened again. The reference of the exact program differentiates the conditions of stationarity and of the core for the coordinate directly and uses no multiplier and no product with the response matrix; the conditions themselves, the models and the spin conventions are common to both sides.
No sentence, table, listing or pseudocode was copied. Two of the papers describe steps of an iteration on pages that were read (p. 6611 and p. 8725); the [design](../design/mp2-gradients.md#choices-b2) names them and does not follow them. No source, docstring, help text or API page of another quantum chemistry program was opened and none was run. Pi, GPT 6.3 Astra reviewed them the same day. It wrote down its own derivation before it read the draft closely and compared the papers on page images; it found no wrong sign or factor in a displayed equation and no procedure taken from a paper.
Pi, Claude Opus 5.6, the model of the drafter, judged the findings in another session and entered the corrections: how the planned verifier finds the multipliers at a residual, two budgets, the sign of the level differences in the preconditioner, the closed shell at a residual, the null vector of an axial molecule, a core outside the assumptions, further exact checks. No human has read the sources or the derivation. Nothing is implemented.

<a id="m10-contraction-provenance"></a>
**2026-12-27, documents of part C.** The same agent wrote them in the same session as those of part B2, from the equations of parts A to B2, the gradient documents and the public headers and source of `scf_gradient` of MahoQC, and the pages listed in the [notes](../notes/mp2/m10-mp2-gradients-notes.md#contraction-comparison). Page 277 of Frisch et al. lists steps of two programs; the [design](../design/mp2-gradients.md#contraction-schedule) states where its own schedule comes from.
The energies of PySCF in the [plan](../verification/mp2-gradients.md#rohf-forces-external) are black-box results of the preparation of 2026-12-26 and were not computed again. Nothing was copied, and no other quantum chemistry program was opened or run. Pi, GPT 6.3 Astra reviewed them the same day in a session of its own, with a derivation of its own and the papers on page images; it found no wrong sign or factor in a displayed equation and no structure taken from a paper or a program.
Pi, Claude Opus 5.6, the model of the drafter, judged the findings in another session and entered the corrections: two missing inputs of the contraction, the calibrations, the reach of the energy differences, the input of the planned fixture, budgets, the conditions of the sum rules, the memory without doubles, the external comparison, further exact checks. No human has read the sources or the derivation. Nothing is implemented.

<a id="m10-density-matrix-provenance"></a>
**2026-12-27, documents of part D.** Pi, Claude Opus 5.6, in another session than those of the parts before, wrote the documents and the symbolic program from the owner decisions, the pages listed in the [notes](../notes/mp2/m10-mp2-gradients-notes.md#density-matrix-comparison), the equations of parts A0 to C, the documents and headers of the module `rdm` and the sources of the SCF driver and of `mahoqc-mp2` and `mahoqc-scf-gradient` of MahoQC, and earlier AI-assisted working material, which other models had reviewed. The reference of the exact program applies general operators to determinants.
Names of keys, members and files, the order of steps and the checks follow from the existing programs of MahoQC. No sentence, table, listing or pseudocode was copied. No source, docstring, help text or API page of another quantum chemistry program was opened and none was run. The drafter had read the descriptions of the two events above. Pi, GPT 6.3 Astra reviewed the documents the same day. It derived the coefficients, contractions and traces before it read the draft closely and compared the papers on page images; it found no wrong sign or factor in a displayed equation and nothing copied.
Pi, Claude Opus 5.6, the model of the drafter, judged the findings in another session and entered the corrections: the elements whose derivative is zero, the operators that fix the matrices of a closed shell, the size of an occupation above one, the rule of the run checks for defects of either sign and their records, the order of errors and of publication, budgets and tests of the plan, further exact checks. No human has read the sources or the derivation. No production code is implemented.

<a id="m10-path-provenance"></a>
**2026-12-27, documents of part E.** The same agent wrote them in the same session as those of part D, from the owner decisions, the documents and sources of `optimization`, `frequencies`, the evaluator of `scf_gradient` and both executables of MahoQC, the equations of parts B to D and earlier AI-assisted working material, which other models had reviewed. No paper gave an equation. No other quantum chemistry program was opened or run, and nothing was copied. Pi, GPT 6.3 Astra reviewed the documents the same day with a derivation of its own; it found no wrong sign or factor in a displayed equation and nothing copied.
Pi, Claude Opus 5.6, the model of the drafter, judged the findings in another session and entered the corrections: one more derivative in an assumption, the reach of the conditions on errors, the proof for equal spaces, keys and echo of the two programs, what a warning collected over several points means, the records of a run, the geometries, budgets and synthetic tests of the plan, further exact checks. No human has read the derivation. No production code is implemented.

On 2026-12-27 Pi, GPT 6.3 Astra checked the last corrections of parts A and B, B2 and C, D and E together and read across parts A0 to E, with the repository checks and the symbolic tests and without a new comparison with other programs. Its nine findings on the agreement of the parts, the plan and the records were entered by Claude Code.
Apart from the two disclosures above no source code or generated documentation of internals of another quantum chemistry program was read for this work, and nothing was copied or translated. The runs of PySCF in the preparation were otherwise black-box runs.

<a id="m10-densities-verifier-provenance"></a>
**2026-12-27, verifier of part A.** Pi, Claude Opus 5.6 wrote [`mp2-gradient-oracle.py`](../../tools/reference/mp2-gradient-oracle.py) and its [fixture](../../modules/posthf/tests/data/mp2-densities.json) before the C++ code of the densities, from the [formulation](../formulation/mp2/mp2-densities.md), the [derivation](../derivations/mp2/mp2-densities.md) and the [plan](../verification/mp2-gradients.md#oracle). It imports nothing from MahoQC. For conventions the author read headers of `io`, a test and three programs of MahoQC, and copied no code; the sources of `posthf` and `cc` were not read. No new literature was used.
The same day Pi, GPT 6.3 Astra reviewed it. It first computed two models with a program of its own from the equations, then all of them, and found no wrong number, but gaps in the controls: the part of $\Theta$ outside the orbital space was tested along one direction only, the check of a file accepted a small error in an amplitude and wrong metadata, and the lists of active orbitals were common to both parts without a test.
Pi, Claude Opus 5.6, the model of the author, judged the findings in another session, confirmed them and closed the gaps; the fixture did not change. No source, docstring, help text or API page of another quantum chemistry program was opened by any of them and none was run; nothing was copied or translated. No human has reviewed the program.

<a id="m10-response-verifier-provenance"></a>
**2026-12-27, verifier of part B.** Pi, Claude Opus 5.6 wrote [`mp2_gradient_response.py`](../../tools/reference/mp2_gradient_response.py) and its [fixture](../../modules/response_gradient/tests/data/response.json) before the C++ code of the response, from the [formulation](../formulation/gradients/orbital-response.md), the [derivation](../derivations/gradients/orbital-response.md), the [design](../design/mp2-gradients.md#response) and the [plan](../verification/mp2-gradients.md#oracle-b). It imports nothing from MahoQC but the verifier of part A.
The symbolic program of the response, the solver written at the same time and the sources of `posthf`, `cc` and the gradients were not read. No new literature was used.
The same day Pi, GPT 6.3 Astra reviewed it. Before reading the program it calculated two models in fractions with a program of its own, then all 21 exact ones, and found every value equal. It rejected the scales of the budgets: they counted products with amplitudes that do not exist, left out the rounding of unit vectors in the error of the matrix, and had no second derivation; the check of a file accepted a negative scale and a wrong JSON type.
Pi, Claude Opus 5.6, the model of the author, judged the findings in another session, derived both rules again, corrected the scales in both parts and wrote a second derivation of all scales. No value outside the scales changed, and the fixture of part A keeps its bytes.
In a second review Pi, GPT 6.3 Astra calculated all scales in fractions from the numbers of the fixture and found all of them equal. It found that the check still accepted `false` or `1.0` for a count of eigenvalues, that the second derivation relied on the first for whether there are scales, and that the texts did not give the order of the propagation. Pi, Claude Opus 5.6 judged this in a further session, added both controls and those of shapes, and completed the texts; no byte of either fixture changed. No source, docstring, help text or API page of another quantum chemistry program was opened by any of them and none was run; nothing was copied or translated. No human has reviewed the program.

<a id="m10-response-code-provenance"></a>
**2026-12-27, code of part B, step 2.** Pi, Claude Opus 5.6, in another session than the author of the verifier, wrote [`response_gradient`](../design/mp2-gradients.md#response), `scf::two_electron_part`, their tests, two measuring programs and the [record](../verification/mp2-gradients.md#part-b-results) from the [formulation](../formulation/gradients/orbital-response.md) with its derivation, the design and the plan. Of the verifier it printed the documentation string at the head of the program, which states the format, names both methods and lists the scales, and it read the report of its author, which describes the methods in a table; no other line of the program was read. No formula or method of the verifier is in the code.
The code that forms the scales in the tests follows the [order of the propagation](../verification/mp2-gradients.md#scales-b) in the plan. It agreed with all numbers of the fixture in the first run, and the module agreed with all 28 models within the budgets at once; neither was adapted to the other. The linear solver, the Fock contraction and the measuring of a metric are those of MahoQC. No paper was opened and no new literature was used.
No source, docstring, help text or API page of another quantum chemistry program was opened, none was run, and nothing was copied or translated. The model may have met such code in its training; names, division and order of the operations are those of the MahoQC documents. The implementer had read the descriptions of the two events above.
The same day Pi, GPT 6.3 Astra reviewed it. Before reading the code it derived the equations from the Lagrangian, and later calculated $\mathbf y$, $\mathbf A$ and all results of two models with a program of its own from the inputs of the fixture. It found a finite wrong multiplier after an overflow, two gaps in the checks of the input, four planted faults that no test saw and wrong statements in the record of the stress case.
Pi, Claude Opus 5.6, the model of the implementer, judged the findings in another session, reproduced them first and made the [corrections](../verification/mp2-gradients.md#part-b-review). No equation, policy value or fixture changed. The [generator](../../tools/reference/response-calibration.py) of the calibration inputs was added; its diffuse functions are thirds of exponents of 6-31G by a rule made for this purpose and no published set. No source, docstring, help text or API page of another quantum chemistry program was opened by either of them, none was run, and no paper was opened.
In a second review of the same day Pi, GPT 6.3 Astra found that the argument about underflow does not hold for MPFR, which has no subnormal numbers. Pi, Claude Opus 5.6 reproduced this in a further session and added the refusal, tests and [corrected texts](../verification/mp2-gradients.md#part-b-review-2). It also entered three [decisions of the owner](../design/mp2-gradients.md#response-settings) on the settings, one refused case and the missing test of stability. No equation or fixture changed, no paper was opened, and no material of another quantum chemistry program was opened or run. No human has reviewed the code.

<a id="m10-rohf-response-verifier-provenance"></a>
**2026-12-27, verifier of part B2.** Pi, Claude Opus 5.6 wrote [`mp2_gradient_rohf.py`](../../tools/reference/mp2_gradient_rohf.py) and its [fixture](../../modules/response_gradient/tests/data/rohf-response.json) before the C++ code of the response of ROHF, from the [formulation](../formulation/gradients/rohf-response.md), the [derivation](../derivations/gradients/rohf-response.md), the [design](../design/mp2-gradients.md#rohf-response) and the [plan](../verification/mp2-gradients.md#oracle-b2). It imports nothing from MahoQC but the verifiers of parts A and B.
The production code of the gradients, `posthf` and `cc` was not read; of the tests of `response_gradient` the reader of the fixture and the CMake file were. A command of the author included the head of the [symbolic program](../../tools/symbolic/verify_rohf_response.py) of this part, but its output was cut off before it, and it was not seen. No new literature was used.
The same day Pi, GPT 6.3 Astra reviewed it. Before reading the program it calculated five models in fractions with a program of its own from the equations, then all 23 exact ones, and found every value equal; it propagated the budgets of 22 models by a program of its own and found the same six digits. It found one false acceptance by the check of a file, smaller gaps in the controls and in the messages, and texts that were incomplete or claimed too much.
Pi, Claude Opus 5.6, the model of the author, judged the findings in another session, reproduced them and entered the [corrections](../verification/mp2-gradients.md#oracle-b2-review): the choice of the precision in the check, a control of the order of the pairs, the wording of the order of propagation, the table of visible faults, calculated again by a program of its own. No value and no byte of a fixture changed, and no factor or tolerance of a budget.
No source, docstring, help text or API page of another quantum chemistry program was opened by any of them and none was run; nothing was copied or translated. Author and judge are the same model. No human has reviewed the program.

<a id="m10-rohf-response-code-provenance"></a>
**2026-12-28, code of part B2.** Pi, Claude Opus 5.6, in another session than the authors of the documents, of the verifier and of part B, extended [`response_gradient`](../design/mp2-gradients.md#rohf-response) to ROHF, with its tests, the measuring program and its [generator](../../tools/reference/response-calibration.py) and the [record](../verification/mp2-gradients.md#part-b2-results), from the [formulation](../formulation/gradients/rohf-response.md) with its derivation, the design and the plan. Of the verifier it printed the documentation string at the head, which states the format, names both methods and repeats the order of the propagation of the plan; it read the plan's description of the methods and the report of the judge of the verifier. No other line of the program was read, and none of its formulas or methods is in the code.
The scales of the budgets in the tests follow the [order of the plan](../verification/mp2-gradients.md#scales-b2). In the first complete run they agreed with all numbers of the fixture and the module agreed with all 26 models; neither was adapted to the other. The geometry of Li3 is that of the published energy in the tests of `cc`; no paper was opened and no new literature was used.
No source, docstring, help text or API page of another quantum chemistry program was opened, none was run, and nothing was copied or translated. The model may have met such code in its training; names, division and order of the operations are those of the MahoQC documents. The implementer had read the descriptions of the two events above.
The same day Pi, GPT 6.3 Astra reviewed it. Before reading the code it wrote the equations down from the formulation; it calculated two models with 60 digits by a program of its own and planted 43 faults. It found no wrong number, but a difference of two electron counts that was formed before they were tested, a recorded outcome that could fail the long check, faults that no test saw in two small places, and statements on measurements that were inexact.
Pi, Claude Opus 5.6, the model of the implementer, judged the findings in another session, reproduced them and entered the [corrections](../verification/mp2-gradients.md#part-b2-review). No equation, budget or solver setting changed. No source, docstring, help text or API page of another quantum chemistry program was opened by either and none was run; no new literature was used. No human has reviewed the code.

<a id="m10-contraction-verifier-provenance"></a>
**2026-12-28, verifier of part C.** Pi, Claude Opus 5.6 wrote [`mp2_gradient_contraction.py`](../../tools/reference/mp2_gradient_contraction.py) and its [fixture](../../modules/scf_gradient/tests/data/correlated-gradient.json) before the C++ code of the contraction, from the [formulation](../formulation/gradients/correlated-gradients.md), the [derivation](../derivations/gradients/correlated-gradients.md), the [design](../design/mp2-gradients.md#contraction) and the [plan](../verification/mp2-gradients.md#oracle-c). It imports nothing from MahoQC but the verifiers of parts A, B and B2 and reads the fixtures of parts B and B2.
No production code of the gradients, the integrals, `posthf` or `cc` and no symbolic program was read; of the tests the reader of the fixtures and two CMake files were. No new literature was used.
The same day Pi, GPT 6.3 Astra reviewed it. Before reading the program it calculated three models in fractions with a program of its own from the equations, then all 32 exact ones, and found every value equal. It found a wrong map from shells to nuclei that every model passed, a scale without a second derivation, elements of the stream without a control, no equal levels, and statements that were wrong or too strong.
Pi, Claude Opus 5.6, the model of the author, judged the findings in another session, confirmed them and entered the [corrections](../verification/mp2-gradients.md#oracle-c-review): two maps, two models, one molecule, the controls and the texts. All terms of three models changed with the maps; no factor and no tolerance did, and the fixtures of parts A, B and B2 keep their bytes.
No source, docstring, help text or API page of another quantum chemistry program was opened by any of them and none was run; nothing was copied or translated. Author and judge are the same model. No human has reviewed the program.

<a id="m10-contraction-code-provenance"></a>
**2026-12-28, code of part C, step 1.** Pi, Claude Opus 5.6, in another session than the authors of the documents, of the verifier and of the parts before, wrote the [two-electron weight](../design/mp2-gradients.md#contraction-schedule) in `posthf`, the correlation parts in the loop of [`scf_gradient`](../design/mp2-gradients.md#contraction), the [common function](../design/mp2-gradients.md#mp2-gradient-run), their tests and the [record](../verification/mp2-gradients.md#part-c-results), from the [formulation](../formulation/gradients/correlated-gradients.md), the design, the plan and the existing code of `scf_gradient`, `posthf` and `response_gradient`.
Of the verifier it printed the first 330 lines: the documentation string at the head, which states the format, names the methods and lists the scales, and behind it the class that draws the molecules of the fixture, with the assembly of derivatives with respect to nuclei and the nuclear term, the list of molecules and the list of models. The contraction of the verifier, its amplitudes, its pair density and its scales were not read. No formula or structure of it is in the code; the nuclear term in the code is that of M5. The reader of the fixture in the tests follows the format of the head.
The code that forms the scales in the tests follows the [reading in the plan](../verification/mp2-gradients.md#scales-c). Two faults of the tests were found by the fixture in the first runs: eigenvectors of the overlap that did not stand beside their eigenvalues in the reader of parts B and B2, and an order of two sums in the scale of the dropped modes. The production code agreed with all 37 models in its first complete run and was not adapted.
No paper was opened and no new literature was used. No source, docstring, help text or API page of another quantum chemistry program was opened, none was run, and nothing was copied or translated. The model may have met such code in its training; names, division and order of the operations are those of the MahoQC documents. The implementer had read the descriptions of the two events above.
The same day Pi, GPT 6.3 Astra reviewed the code. Before reading it the reviewer wrote the equations down and calculated two models with rational numbers. Pi, Claude Opus 5.6, the model of the author, judged the findings in another session, reproduced the first three and entered the [corrections](../verification/mp2-gradients.md#part-c-review); no equation, limit or budget changed. The judge opened no source, docstring, help text or API page of another quantum chemistry program and ran none; the report of the review names none. Author and judge are the same model. No human has reviewed the code.

<a id="m10-contraction-evidence-provenance"></a>
**2026-12-28, part C, step 2: evidence and calibrations.** Pi, Claude Opus 5.6, in another session than the one of step 1, wrote the [tests against differences of energies](../../apps/common/tests/test_mp2_gradient_slopes.cpp) with their [formula](../../apps/common/tests/mp2_gradient_points.hpp) and [molecules](../../apps/common/tests/mp2_gradient_cases.hpp), the [measurements](../../apps/common/tests/measure_mp2_gradient.cpp) with their [tool](../../tools/reference/gradient-calibration.py) and the [record](../verification/mp2-gradients.md#part-c-step-2), from the plan, the formulation, the design and the existing tests of steps 1, B and B2.
No production code changed. The production code agreed with every difference in the first **completed** comparison of each case; runs before it ended without a comparison, and what was corrected for them are the tests: the order of the functions of a p shell in the turn about an axis, the place of the hole of OH and the limit of the SCF steps of NH2 ([both](../verification/mp2-gradients.md#part-c-table)). The geometries are those of the plan and of the tests before, two of them of the black-box comparison; the basis sets are those of the library.
No paper was opened and no new literature was used. No source, docstring, help text or API page of another quantum chemistry program was opened, none was run, and nothing was copied or translated.
The same day Pi, GPT 6.3 Astra reviewed the evidence. It derived the formula of the differences and the conditions of the turned determinant itself, formed 66 comparisons again from full digits, projected the orbitals of NH2 on the functions odd under the plane of the nuclei, which showed another state than that of the plan, and found by more random directions a larger ratio for the noise. Pi, Claude Opus 5.6, the model of the author, judged the findings in another session, reproduced five of them with the version that was reviewed and entered the [corrections](../verification/mp2-gradients.md#part-c-step-2-review); no equation, limit, threshold or design constant changed. For the [energies of the preparation](../verification/mp2-gradients.md#part-c-preparation-numbers) the judge calculated with MahoQC alone, with rounded basis data and scaled coordinates; no data, source, docstring, help text or API page of another program was opened and none was run. Author and judge are the same model. No human has reviewed the evidence.

<a id="m10-density-matrices-verifier-provenance"></a>
**2026-12-28, verifier of part D.** Pi, Claude Opus 5.6 wrote [`mp2_gradient_matrices.py`](../../tools/reference/mp2_gradient_matrices.py), its [fixture](../../modules/posthf/tests/data/mp2-density-matrices.json) and the four packed files before the C++ code of the density matrices, from the [formulation](../formulation/mp2/mp2-density-matrices.md), the [derivation](../derivations/mp2/mp2-density-matrices.md), the [design](../design/mp2-gradients.md#density-matrices), the [side-car format](../design/side-car-format.md#rdm-spin-blocks) and the [plan](../verification/mp2-gradients.md#oracle-d). It imports nothing from MahoQC but the verifiers of parts A, B, B2 and C and reads their fixtures, which keep their bytes.
No production code of `posthf`, `response_gradient`, `scf_gradient`, `rdm`, `cc` or the integrals and no symbolic program was read. No new literature was used.
On 2026-12-29 Pi, GPT 6.3 Astra reviewed it. Before reading the program it derived four models in fractions with a program of its own and found all 2,950 elements, the energies, the traces and the packed files equal. It found evidence on the occupations that holds for the sum over the spins alone, controls that did not do what their texts said, terms that no stored element contains, and statements that were too general.
Pi, Claude Opus 5.6, the model of the author, judged the findings in another session, confirmed them and entered the [corrections](../verification/mp2-gradients.md#oracle-d-review), the [reading of the budgets](../verification/mp2-gradients.md#scales-d) and the comparison with [given matrices](../verification/mp2-gradients.md#given-d). No number of the fixture, no factor and no tolerance changed.
No source, docstring, help text or API page of another quantum chemistry program was opened by any of them and none was run; nothing was copied or translated. Author and judge are the same model. No human has reviewed the program.

<a id="m10-density-matrices-code-provenance"></a>
**2026-12-29, code of part D, step 1.** Pi, Claude Opus 5.6, in another session than those of the documents and of the verifier, wrote the [density matrices](../../modules/posthf/include/mahoqc/posthf/density_matrices.hpp) in `posthf`, what the [common function](../../apps/common/mp2_gradient.hpp) hands on, and the tests, from the [formulation](../formulation/mp2/mp2-density-matrices.md), the [derivation](../derivations/mp2/mp2-density-matrices.md), the [design](../design/mp2-gradients.md#density-matrices) and the [plan](../verification/mp2-gradients.md#part-d), and with the sources of `posthf`, `rdm`, `response_gradient`, `scf_gradient` and `io` of MahoQC.
Of the [verifier](../../tools/reference/mp2_gradient_matrices.py) the text at its beginning, with the format of the fixture and the order of the budgets, and about 200 lines of code behind it were read: the order of the elements, the reading of a model and a part of its first way, full tensors over turned spin orbitals. Its fixture is used; no formula or structure was taken from its code, and the library uses none of the ways of that part. No new literature was used. What the design had left open is entered there: the sums that the densities phase returns, the types for the two frames, two readings of limits, what the common function keeps.
No source, docstring, help text or API page of another quantum chemistry program was opened and none was run; nothing was copied or translated. The author is the model that wrote the design and the verifier.
The same day Pi, GPT 6.3 Astra reviewed it in two sessions, after a derivation of its own and with a calculation of one model in fractions, compared the structure of the code with that of the verifier and saw nothing taken from it. Pi, Claude Opus 5.6, the model of the author, judged the findings in another session and made the [corrections](../verification/mp2-gradients.md#part-d-review), from the same documents and the sources of MahoQC. No equation, limit or budget changed. Neither opened a source, docstring, help text or API page of another quantum chemistry program. No human has reviewed the code.

<a id="diis-history-provenance"></a>
**2026-12-28, between parts C and E: length of the DIIS history.** After an investigation by the same model in another session, Pi, Claude Opus 5.6 raised the [limit of the stored pairs](../design/scf.md#diis-length) in [`scf`](../../modules/scf/include/mahoqc/scf/extrapolation.hpp) from 8 to 30 for types with more than 53 bits (owner decision of the same day) and wrote the [tests](../verification/scf.md#diis-tests), the [measurement of the limits](../verification/scf.md#diis-limits-measured) and the [record](../verification/scf.md#diis-history).
[`DII-EQ-001`](../formulation/scf/hartree-fock.md#dii-eq-001) and [`DII-EQ-002`](../formulation/scf/hartree-fock.md#dii-eq-002) leave the number of vectors open and did not change. The account with $n+1$ pairs is our argument for the ideal linear model, not a statement of a source. The review read both papers of Pulay, and the judge read pp. 395–396 of Pulay (1980) and the steps of the procedure in Pulay (1982) again. The value 30 has no source; it is a calibration.
No source, docstring, help text or API page of another quantum chemistry program was opened, none was run, and nothing was copied or translated. The model may have met such code in its training; names and rules are those of the MahoQC documents.
Pi, GPT 6.3 Astra reviewed the change with own models, scans and mutations and rejected it, since 30 pairs from the first step change the state or lose the convergence of stretched molecules. Pi, Claude Opus 5.6 judged it in a further session and added the [gate](../verification/scf.md#diis-gate): the longer history holds only while the residual is below the default threshold of binary64. The gate was proposed by Claude Opus 5.6, which directs the work, on condition that the measurements support it, and accepted by the owner on 2026-12-29; no source gives it, Pulay (1980) only the purpose of the method near the solution. No human has reviewed it.

## Gausslet line (G3)

| Topic | Literature | Notes | Derivation | Formulation | Symbolic checks | Design | Implementation | Tests | Verification | Status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Closed-shell energy, Fock action, solution in a trial space, error estimates, one spin orbital, shares | [White (2026)](../references/bibliography.md#white-2026) (4)–(7); M3 and G2; own estimates | [G3](../notes/gausslet/g3-gausslet-rhf-notes.md) | [`GRH-EQ-101`](../derivations/gausslet/gausslet-rhf.md#grh-eq-101)–[`GRH-EQ-109`](../derivations/gausslet/gausslet-rhf.md#grh-eq-109), [`GRH-EQ-115`](../derivations/gausslet/gausslet-rhf.md#grh-eq-115) | [`GRH-EQ-001`](../formulation/gausslet/gausslet-rhf.md#grh-eq-001)–[`GRH-EQ-011`](../formulation/gausslet/gausslet-rhf.md#grh-eq-011) | [Exact steps](../../tools/symbolic/verify_gausslet_rhf.py) | [G3](../design/gausslet-rhf.md#implementation-a) | Part A: [`determinant.hpp`](../../modules/gausslet_scf/include/mahoqc/gausslet_scf/determinant.hpp), [`errors.hpp`](../../modules/gausslet_scf/include/mahoqc/gausslet_scf/errors.hpp), [`compensated_sum.hpp`](../../modules/gausslet_scf/include/mahoqc/gausslet_scf/compensated_sum.hpp); part B: [`solver.hpp`](../../modules/gausslet_scf/include/mahoqc/gausslet_scf/solver.hpp) | [probe](../../modules/gausslet_scf/tests/test_determinant.cpp) with [solver](../../modules/gausslet_scf/tests/solving.hpp) and [second derivatives](../../modules/gausslet_scf/tests/stability.hpp), checkers [A](../../tools/symbolic/determinant_gausslet.py) and [B](../../tools/symbolic/solve_gausslet.py) | [Plan](../verification/gausslet-rhf.md), [record A](../verification/gausslet-rhf.md#part-a-record), [record B](../verification/gausslet-rhf.md#part-b-record) | Part A implemented, reviewed twice and corrected by AI; part B implemented, reviewed twice and corrected by AI, S1 chosen for Be at both $\gamma$ with the fixed list of the owner; shares proposed |
| Virial relation, reference energies for atoms and two nuclei by two routes | own derivation; energies of [Cinal (2020)](../references/bibliography.md#cinal-2020), [Mitin (2000)](../references/bibliography.md#mitin-2000) and [Laaksonen et al. (1986)](../references/bibliography.md#laaksonen-1986) for comparison only | [G3](../notes/gausslet/g3-gausslet-rhf-notes.md#reference-pilot) | [`GRH-EQ-110`](../derivations/gausslet/gausslet-rhf.md#grh-eq-110)–[`GRH-EQ-114`](../derivations/gausslet/gausslet-rhf.md#grh-eq-114) | – (test code) | the same | [G3](../design/gausslet-rhf.md#implementation-c) | none (test code) | [route 1](../../modules/gausslet_scf/tests/test_reference_charges.cpp), [route 2](../../modules/gausslet_scf/tests/test_reference_projection.cpp), [checker](../../tools/symbolic/reference_gausslet.py) | [Plan](../verification/gausslet-rhf.md#references), [record C](../verification/gausslet-rhf.md#part-c-record) | Both routes implemented, reviewed, corrected twice and accepted by AI; published numbers compared with the papers by a second AI reader; reference energies proposed |
| Error of the diagonal rule for self-consistent orbitals, relaxation | results of G2; own derivation | [G3](../notes/gausslet/g3-gausslet-rhf-notes.md#relaxation-pilot) | [`GRH-EQ-108`](../derivations/gausslet/gausslet-rhf.md#grh-eq-108), [`GRH-EQ-109`](../derivations/gausslet/gausslet-rhf.md#grh-eq-109), [`GRH-EQ-103`](../derivations/gausslet/gausslet-rhf.md#grh-eq-103), [`GPB-EQ-110`](../derivations/gausslet/product-basis.md#gpb-eq-110), [`GPB-EQ-113`](../derivations/gausslet/product-basis.md#gpb-eq-113) | [`GPB-EQ-009`](../formulation/gausslet/product-basis.md#gpb-eq-009), [`GPB-EQ-010`](../formulation/gausslet/product-basis.md#gpb-eq-010) | [Exact steps](../../tools/symbolic/verify_gausslet_rhf.py) | [G3](../design/gausslet-rhf.md#implementation-d) | none (test code) | [open function](../../modules/gausslet_scf/tests/open_function.hpp), [probe](../../modules/gausslet_scf/tests/test_open_function.cpp), [checker](../../tools/symbolic/relax_gausslet.py), with the [probe](../../modules/gausslet_product/tests/test_complete.cpp) and the [checker](../../tools/symbolic/complete_gausslet.py) of G2 | [Plan](../verification/gausslet-rhf.md#relaxation), [record D](../verification/gausslet-rhf.md#part-d-record) | Implemented (part D), reviewed by AI, corrected, rechecked by AI, corrected again and accepted by the AI reviewer; no human review |

2026-12-28, implementation of G3 A, AI assistance: Pi, Claude Opus 5.6. Fock action, energy and residual follow [`GRH-EQ-002`](../formulation/gausslet/gausslet-rhf.md#grh-eq-002), [`GRH-EQ-004`](../formulation/gausslet/gausslet-rhf.md#grh-eq-004), [`GRH-EQ-005`](../formulation/gausslet/gausslet-rhf.md#grh-eq-005) and [`GRH-EQ-010`](../formulation/gausslet/gausslet-rhf.md#grh-eq-010), the fields [`GRH-EQ-106`](../derivations/gausslet/gausslet-rhf.md#grh-eq-106) and [`GRH-EQ-107`](../derivations/gausslet/gausslet-rhf.md#grh-eq-107). Written from the accepted MahoQC documents, the headers of G1 and G2 and mathematics. No new equation, source, default or limit; no header of another module changed.
Review the same day by Pi, GPT 6.3 Astra (5 major and 2 minor findings, REJECT); judgement and corrections by Pi, Claude Opus 5.6 in another session than the implementation. The reviewer then checked the corrections (2 major and 3 minor findings, REJECT); Pi, Claude Opus 5.6 judged and [corrected](../verification/gausslet-rhf.md#a-review) this in a further session. A last look ended with ACCEPT WITH MINOR CHANGES, entered by the orchestrating agent, Claude Opus 5.6. The [compensated sum](../design/gausslet-rhf.md#compensated), its bound and the [screen](../design/gausslet-rhf.md#rounding) for underflow are own elementary error analysis; that the error of a rounded sum of two numbers can be formed exactly is textbook knowledge of floating-point arithmetic.
No QC implementation consulted, copied, translated or requested from AI; no known relevant prior exposure or external QC comparison. No human has reviewed it.

2026-12-28, implementation of G3 B, AI assistance: Pi, Claude Opus 5.6. The solver follows [`GRH-EQ-006`](../formulation/gausslet/gausslet-rhf.md#grh-eq-006) to [`GRH-EQ-009`](../formulation/gausslet/gausslet-rhf.md#grh-eq-009) and [`GRH-EQ-115`](../derivations/gausslet/gausslet-rhf.md#grh-eq-115), the test of stability [`GRH-EQ-103`](../derivations/gausslet/gausslet-rhf.md#grh-eq-103). Written from the accepted MahoQC documents, part A, the headers of G1, G2 and `scf`, the source of MahoQC's own `scf` and mathematics. No new equation, source or default; no limit of the plan changed; no header of G1, G2 or `scf` changed. The private prototype of the drafter gave planning times only, its code was not used. One interface differs from the accepted design in two arguments ([sizes](../design/gausslet-rhf.md#implementation-b)). No QC implementation consulted, copied, translated or requested from AI; no known relevant prior exposure or external QC comparison. Pi, GPT 6.3 Astra reviewed it and rejected it (1 blocker, 7 major, 2 minor findings, 1 nit). Pi, Claude Opus 5.6 judged the findings in another session, reproduced the blocker and the major ones, and made the [corrections](../verification/gausslet-rhf.md#b-review); implementer and judge are the same model. The rule that replaced stalled starts was withdrawn. While this judgement was under way, the owner decided on a [fixed list of starts](../verification/gausslet-rhf.md#be-list) for Be. In a further session Pi, Claude Opus 5.6 found that the implementer had run one of the ten cases before the decision, entered the fixed list and this reservation in the plan, then ran the list. The owner was told after the runs and confirmed the list with this knowledge. Pi, GPT 6.3 Astra checked the corrections and the list and rejected them (1 major, 6 minor findings); Pi, Claude Opus 5.6 judged this in one more session and [corrected](../verification/gausslet-rhf.md#b-review) it. A third look by Pi, GPT 6.3 Astra ended with a rejection too (1 major, 2 minor findings), judged and corrected by Pi, Claude Opus 5.6 in the same way; the last look by Pi, GPT 6.3 Astra accepted these corrections without a finding. The same declarations on sources hold for all reviews, judgements and corrections. No human has reviewed it.

2026-12-29, correction of G3 B after a failure in the CI, AI assistance: Pi, Claude Opus 5.6, in another session than those before. The [allowance for a rising energy](../design/gausslet-rhf.md#allowance) contains an estimate of the rounding of both energies (owner decision). It follows from the counts of the [rounding](../design/gausslet-rhf.md#rounding) and the usual assumption of independent errors, was written before the first run with it, and is tested with seven kernels of the back end ([record](../verification/gausslet-rhf.md#b-kernels)). `AGENTS.md`, the source policy, the notation, the formulation and the design of G3 were read in full before the work, of the verification document the plan and the record of part B. No paper was opened. No QC implementation consulted, copied, translated or requested from AI; no external QC comparison. The model may have met descriptions of comparable rules in its training. Pi, GPT 6.3 Astra reviewed it and rejected it (1 major, 6 minor findings, 1 nit). Pi, Claude Opus 5.6, the model of the implementer, judged the findings in another session, accepted them and [corrected](../verification/gausslet-rhf.md#b-kernels-review) tests, comments and texts; the rule and all results are unchanged. The same declarations on sources hold for this judgement. The reviewer checked the corrections (1 major finding, on the time of a test, and 1 nit); Claude, Opus 5.6 entered both. No human has reviewed it.

2026-12-29, sizes of G3 B after the [longer history](#diis-history-provenance) of `scf`, AI assistance: Pi, Claude Opus 5.6, in another session than those before. The [size of the small problem](../design/gausslet-rhf.md#small-problem) follows the longest history of the type; a test measures `scf` with a full one ([record](../verification/gausslet-rhf.md#b-history)). The count comes from the source of MahoQC's own `scf`. `AGENTS.md`, the source policy, the notation and the design of G3 were read in full before the work, of the design of `scf` the sections on the iteration and the length of the history. No equation, threshold or limit changed; no paper was opened. No QC implementation consulted, copied, translated or requested from AI; no external QC comparison. The model may have met descriptions of comparable methods in its training. Pi, GPT 6.3 Astra reviewed it and rejected it (1 major, 2 minor findings, 1 nit). Pi, Claude Opus 5.6, the model of the implementer, judged the findings in another session, accepted them and [corrected](../verification/gausslet-rhf.md#b-history-review) texts, comments and tests: the sizes state what they assume of the workspace of the eigensolver, and a new test asks the back end. No size and no result changed. `AGENTS.md`, the source policy, the notation and the design of G3 were read in full for this too, and the design of `linalg` on the workspace. The same declarations on sources hold for this judgement. The reviewer accepted the corrections without a finding. No human has reviewed it.

2026-12-29, implementation of G3 D, AI assistance: Pi, Claude Opus 5.6. Test code only. The open function follows [`GRH-EQ-109`](../derivations/gausslet/gausslet-rhf.md#grh-eq-109), the estimate of the relaxation [`GRH-EQ-108`](../derivations/gausslet/gausslet-rhf.md#grh-eq-108) with the rules of the [plan](../verification/gausslet-rhf.md#relaxation), the error of the rule [`GPB-EQ-009`](../formulation/gausslet/product-basis.md#gpb-eq-009) with the programs of part C of G2, which were not changed. The second derivatives with complete integrals for a small set follow [`GRH-EQ-103`](../derivations/gausslet/gausslet-rhf.md#grh-eq-103) with the integrals of [`GPB-EQ-010`](../formulation/gausslet/product-basis.md#gpb-eq-010) in place of the diagonal ones.
*Read in full before the work:* [`AGENTS.md`](../../AGENTS.md), [`SOURCE_INDEPENDENCE.md`](../../SOURCE_INDEPENDENCE.md), the [notation](../formulation/notation.md), formulation, derivations and design of G3, its plan and record of part B, and of G2 the plan, sample and record of part C with their design. Written from these documents, the test code of G2 and of G3 A and B, the headers of the modules and mathematics. The private prototype of the drafter gave the numbers that the notes print; its code was not opened. No paper was opened. No new equation ID, source or default; no size, limit or rule of the plan and no header of a library changed. No QC implementation consulted, copied, translated or requested from AI; no external QC comparison. The model may have met descriptions of comparable methods in its training. No human has reviewed it.

2026-12-29, review and judgement of G3 D, AI assistance: Pi, GPT 6.3 Astra (review, REJECT: 4 major and 8 minor findings, 1 nit) and Pi, Claude Opus 5.6 (judgement and corrections, in another session than the implementation; the model of the implementer). Test code and documents only; [what changed](../verification/gausslet-rhf.md#d-review). The sum of error, uncertainty and relaxation and its comparison with the gate were formed by the first version, against the order of the plan, and removed; the owner had been told of them [before part E](../verification/gausslet-rhf.md#d-share). The judge read the policies, notation, formulation, derivations, design, plan and records of parts B and D in full, part C of G2, both reports, and the code of the checkers and probes that part D uses. New code was written from these and from mathematics: the counts of nodes, roundings and pairs, the model for the assembly, the list of the tests. No new equation ID, source or default; no size, limit or rule of the plan changed. The probes and checkers of G2 and of part B and all headers of the library are unchanged. No QC implementation consulted, copied, translated or requested from AI; no external QC comparison. No human has reviewed any of it.

2026-12-29, recheck and second correction of G3 D, AI assistance: Pi, GPT 6.3 Astra (recheck of the corrections, REJECT: 1 major and 2 minor findings, 1 nit) and Pi, Claude Opus 5.6 (second judgement and correction, in a third session; the model of the implementer). [What changed](../verification/gausslet-rhf.md#d-recheck): the checker tests the record of the orbitals and the summaries of the starts against their sources also when they are read, and the list of the tests tells the groups of G2 from those of this part; the texts on this. The probe, the libraries, all other programs, sizes, limits and rules are unchanged, and no result changed. `AGENTS.md`, the source policy, the notation, the design of G3, its plan and the record of part D were read in full, and the code of the checker; of the checkers of G2 and of part B the parts that write and test records. No new equation ID, source or default. No QC implementation consulted, copied, translated or requested from AI; no external QC comparison. The model may have met descriptions of comparable methods in its training. No human has reviewed it.

2026-12-29, last look at G3 D, AI assistance: Pi, GPT 6.3 Astra (read-only; ACCEPT WITH MINOR CHANGES, 1 minor finding and 1 nit, both on wording). Claude Code (Claude Opus 5.6), the orchestrating agent, entered them, ran the whole part again and brought its [runs](../verification/gausslet-rhf.md#d-last) up to date. No code changed. No QC implementation consulted, copied, translated or requested from AI. No human has reviewed it.

2026-12-28, implementation of G3 C, route 1 and Gaussian rows, AI assistance: Pi, Claude Opus 5.6. The program follows [`GRH-EQ-110`](../derivations/gausslet/gausslet-rhf.md#grh-eq-110) to [`GRH-EQ-113`](../derivations/gausslet/gausslet-rhf.md#grh-eq-113), the expected one-electron energies [`GPB-EQ-112`](../derivations/gausslet/product-basis.md#gpb-eq-112). Written from the accepted MahoQC documents, the headers of `core` and `linalg` and mathematics; the rule of Gauss, the recurrences of Legendre and Laguerre polynomials, the integral beyond the last node, the extrapolation by the shortest commutator, which MahoQC has since M3, and the closed forms by Fourier transforms are textbook mathematics or own algebra. The private prototype of the drafter gave the numbers that the plan prints; its code was not opened, nor was any for route 2, which another session writes. The papers of the published numbers were not opened again. No new equation ID or source; no size, limit or rule of the plan changed. No QC implementation consulted, copied, translated or requested from AI; no known relevant prior exposure or external QC comparison. No human has reviewed it.

2026-12-28, implementation of G3 C, route 2, AI assistance: Pi, Claude Opus 5.6, in another session than route 1. The program follows [`GRH-EQ-112`](../derivations/gausslet/gausslet-rhf.md#grh-eq-112), [`GRH-EQ-114`](../derivations/gausslet/gausslet-rhf.md#grh-eq-114) with its Gauss orders and the closed-shell equations. Written from the accepted MahoQC documents, the common frame without numerical code, the headers of `core` and `linalg` and mathematics; Newton's method for the nodes of Gauss, the recurrence of Legendre polynomials, Cholesky factors and damping are textbook mathematics. The program of route 1, its scratch files and all private prototypes stayed closed; the numbers of route 1 and descriptions of it in words were known from the record and the design. The [change after the comparison](../verification/gausslet-rhf.md#c-route-2) is recorded. No new equation ID or source; no size, limit or rule of the plan changed. No QC implementation consulted, copied, translated or requested from AI; no known relevant prior exposure or external QC comparison. No human has reviewed it.

2026-12-29, reviews and corrections of G3 C, AI assistance: Pi, GPT 6.3 Astra reviewed the first session (3 major and 6 minor findings, 1 nit) and then route 2 (1 major finding, 1 major one of process, 3 minor) and rejected both. Pi, Claude Opus 5.6, the model of both implementers, judged the findings in a third session, reproduced the major ones, accepted all but a part of one and made the [corrections](../verification/gausslet-rhf.md#c-review). The statement on the last terms of the tail sum is own elementary analysis; that orthonormal vectors with a small residual have their levels near eigenvalues is textbook linear algebra. Each route was corrected from its own equations.

**Required reading that was not done.** [`AGENTS.md`](../../AGENTS.md) and the task demanded that [`SOURCE_INDEPENDENCE.md`](../../SOURCE_INDEPENDENCE.md) and the [notation](../formulation/notation.md) be read in full before the work. According to their transcripts neither implementing session of part C did so. The session of route 2 never opened either file. The session of route 1, the frame, the checker and the Gaussian rows only counted their lines; two lines of the notation, the anchor of the section on G3 and an entry of the history, appeared in the result of a search. The transcripts also do not establish that either session read the [formulation of G3](../formulation/gausslet/gausslet-rhf.md) in full: the first one listed its directory and saw some of its lines in the result of a search, the second one saw the sections of derivation and plan on the references and the change of the design. Both had the equations of the references. The judge read the formulation before correcting the work. `AGENTS.md`, which has a summary of the source policy, was in the context of both. The entries above of 2026-12-28 did not say this.
The transcripts show no prohibited source: all commands and files of both sessions concern this repository, the private notes on it, and the installed compilers and libraries; no network access and no other quantum chemistry program occurs in them. This is what the transcripts show, and it does not replace the reading.
The judge read both documents in full on 2026-12-29, before the corrections, and then compared all files of part C with them.

- *Sources:* no conflict found. Every formula in the programs is in [`GRH-EQ-110`](../derivations/gausslet/gausslet-rhf.md#grh-eq-110) to [`GRH-EQ-114`](../derivations/gausslet/gausslet-rhf.md#grh-eq-114) or is general numerical mathematics; identifiers, sizes and limits come from the MahoQC plan or are marked as engineering.
- *Notation, route 2:* coordinates, foci, units, chemists' order of the repulsion, the density matrix of one spin, the indices of $\epsilon_{ba}$ and the meaning of $J$ and $K$ agree. Two comments did not: $p$ was the solution of the linear equation as well as the index of the functions $v_p$, and $i$, $j$ stood for basis functions, for which Greek letters are reserved. Corrected; no number depends on it.
- *Route 1, frame and checker:* the local symbols ($t$, $T$, $a_l$, $b_l$, $k_l$, $q_l$) are declared where they are used. One density matrix was not defined and is now. No other conflict found.

The same day Pi, GPT 6.3 Astra checked these corrections and rejected them (1 major, 4 minor findings). Pi, Claude Opus 5.6 read `AGENTS.md`, the source policy, the notation, the formulation of G3 and its derivations in a fourth session, reproduced the major finding, accepted all five and made the [second corrections](../verification/gausslet-rhf.md#c-review). No equation, source, size or limit is new. The reviewer accepted them without a finding.

The same day Pi, GPT 6.3 Astra read the published numbers again as [second reader](../verification/gausslet-rhf.md#c-reading), from page images of the papers and before it opened the documents that quote them; every number agrees. The orchestrating agent, Claude Opus 5.6, entered this and four remarks on wording.

No QC implementation consulted, copied, translated or requested from AI in reviews, judgement or corrections; no known relevant prior exposure or external QC comparison. No human has reviewed part C.

**Required reading, G2 and G3 before part C.** The same duty was not met in most of the earlier sessions that drafted, implemented, judged or corrected (reviewers were not counted). According to their transcripts:

- *Documents of G2 and of G3*, all sessions: the source policy was not read, and only parts of the notation were seen.
- *G2 A to D, the private pilots of B and C, and the corrections after the exit review:* neither file was read, except by the implementer of G2 A, who received the first half of the policy and parts of the notation. The other half was requested, but the output was cut to a preview.
- *G3 A:* the first implementing session read both files. The session that continued it after an interruption saw one section of the notation; the sessions that judged and corrected read neither.
- *G3 B:* the implementer read the policy in full and not the notation. The sessions that judged and corrected, and the one on the starts of Be, read neither.

`AGENTS.md`, which has a summary of the policy, was in the context of all of them. The entries on these parts did not say this. The transcripts show no prohibited source, no network access and no other quantum chemistry program; they show what was delivered to a session, not what it knew before.
On 2026-12-29 Pi, GPT 6.3 Astra read both files in full and compared the committed documents and modules of G2 and G3 with them (1 major finding, this one; 9 minor, 1 nit). It found no conflict with the source policy in the content. Pi, Claude Opus 5.6 read both files in full in another session, checked the account above against the transcripts, corrected it for G2 A, and judged the findings. Symbols that broke the notation were replaced and meanings stated more exactly ([notation](../formulation/notation.md#product-gausslet-notation)); no equation changed its meaning. The corrections that it proposed for the design of G3 and for comments of both modules were entered the same day by Claude, Opus 5.6. This comparison came after the work and does not replace the reading before it. No human has reviewed it.
The entries below on the reviews and corrections of G2 A and G2 B, on the exit review of G2 and on the documents of G3 make no statement on prior exposure to source code of other programs. None is documented, and none is declared here in either direction.

2026-12-28, published limits of G3: after the first judgement the orchestrating agent, Claude Opus 5.6, read the [tables](../notes/gausslet/g3-gausslet-rhf-notes.md#published-sources) of five papers supplied by the owner and entered their energies in the plan. The formulas and both reference programs were complete before the papers were opened, and nothing else was taken from them; later only the quadrature orders of the second program were raised, by a condition of exactness.

2026-12-28, documents of G3, AI assistance: Pi, Claude Opus 5.6 (draft of notes, derivations, formulation, design, plan and symbolic program). Written from the MahoQC documents of M3, G1 and G2, the public headers of the modules, the [cited pages](../notes/gausslet/g3-gausslet-rhf-notes.md#sources-read) of two papers and mathematics. Private prototypes gave planning numbers; they used the public headers and the test code of G2.
No published energy was written from memory; places without a source are open. No QC implementation consulted, copied, translated or requested from AI; no external QC comparison. The model may have met descriptions of comparable methods in its training.
The same day Pi, GPT 6.3 Astra reviewed them (12 major and 5 minor findings, REJECT) with programs of its own for He and H2. Pi, Claude Opus 5.6 judged the findings in another session, derived the disputed statements again and made the corrections; [`GRH-EQ-114`](../derivations/gausslet/gausslet-rhf.md#grh-eq-114), [`GRH-EQ-115`](../derivations/gausslet/gausslet-rhf.md#grh-eq-115) and a second private program for the reference energies are new. The reviewer's use of a weak Poisson equation was known to the judge, who wrote the program anew.
The reviewer then looked at the corrected documents (7 major and 2 minor findings, REJECT) and found that the second program had too few quadrature nodes. Pi, Claude Opus 5.6 judged this in a further session, opened the cited pages of the papers and corrected the documents; no equation changed.
Its third, narrow look (3 major and 4 minor findings, REJECT) concerned the choice of the solution, the metric in the kinetic form and the refinement of the integrals; Pi, Claude Opus 5.6 judged and corrected this too, again without a changed equation. Its last look at these points ended with ACCEPT WITH MINOR CHANGES; the orchestrating agent, Claude Opus 5.6, entered the three changes of wording. No human has checked the documents.

## Gausslet line (G2)

| Topic | Literature | Notes | Derivation | Formulation | Symbolic checks | Design | Implementation | Tests | Verification | Status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Product basis, one-body matrix, propagation of errors | results of G1; own bounds | [G2](../notes/gausslet/g2-product-basis-notes.md) | [`GPB-EQ-101`](../derivations/gausslet/product-basis.md#gpb-eq-101)–[`GPB-EQ-105`](../derivations/gausslet/product-basis.md#gpb-eq-105), [`GPB-EQ-114`](../derivations/gausslet/product-basis.md#gpb-eq-114), [`GPB-EQ-111`](../derivations/gausslet/product-basis.md#gpb-eq-111), [`GPB-EQ-112`](../derivations/gausslet/product-basis.md#gpb-eq-112) | [`GPB-EQ-001`](../formulation/gausslet/product-basis.md#gpb-eq-001)–[`GPB-EQ-005`](../formulation/gausslet/product-basis.md#gpb-eq-005), [`GPB-EQ-008`](../formulation/gausslet/product-basis.md#gpb-eq-008) | [Exact steps](../../tools/symbolic/verify_product_gausslet.py) | [G2](../design/gausslet-product.md#implementation-a) | [`plan.hpp`](../../modules/gausslet_product/include/mahoqc/gausslet_product/plan.hpp), [`factors.hpp`](../../modules/gausslet_product/include/mahoqc/gausslet_product/factors.hpp), [`operators.hpp`](../../modules/gausslet_product/include/mahoqc/gausslet_product/operators.hpp), [`errors.hpp`](../../modules/gausslet_product/include/mahoqc/gausslet_product/errors.hpp), [`dense.hpp`](../../modules/gausslet_product/include/mahoqc/gausslet_product/dense.hpp) | [probe](../../modules/gausslet_product/tests/test_product.cpp), [checker](../../tools/symbolic/product_gausslet.py), [two centers](../../tools/symbolic/solve_two_centers.py) | [Part A record](../verification/gausslet-product.md#part-a-record) | Implemented (part A) |
| Two-index interaction, error of the diagonal rule | [White (2017)](../references/bibliography.md#white-2017) (23), (24); [White (2026)](../references/bibliography.md#white-2026) (4)–(6); own error analysis and reference | [G2](../notes/gausslet/g2-product-basis-notes.md) | [`GPB-EQ-106`](../derivations/gausslet/product-basis.md#gpb-eq-106)–[`GPB-EQ-110`](../derivations/gausslet/product-basis.md#gpb-eq-110), [`GPB-EQ-113`](../derivations/gausslet/product-basis.md#gpb-eq-113) | [`GPB-EQ-006`](../formulation/gausslet/product-basis.md#gpb-eq-006), [`GPB-EQ-007`](../formulation/gausslet/product-basis.md#gpb-eq-007), [`GPB-EQ-009`](../formulation/gausslet/product-basis.md#gpb-eq-009), [`GPB-EQ-010`](../formulation/gausslet/product-basis.md#gpb-eq-010) | the same | [G2](../design/gausslet-product.md#implementation-b) | [`factors.hpp`](../../modules/gausslet_product/include/mahoqc/gausslet_product/factors.hpp), [`operators.hpp`](../../modules/gausslet_product/include/mahoqc/gausslet_product/operators.hpp), [`errors.hpp`](../../modules/gausslet_product/include/mahoqc/gausslet_product/errors.hpp), [`dense.hpp`](../../modules/gausslet_product/include/mahoqc/gausslet_product/dense.hpp) | interaction: [probe](../../modules/gausslet_product/tests/test_product.cpp), [checker](../../tools/symbolic/interact_gausslet.py); diagonal rule: [complete integrals](../../modules/gausslet_product/tests/complete.hpp), [probe](../../modules/gausslet_product/tests/test_complete.cpp), [checker](../../tools/symbolic/complete_gausslet.py) | [Part B record](../verification/gausslet-product.md#part-b-record), [part C record](../verification/gausslet-product.md#part-c-record) | Interaction implemented (part B); error of the diagonal rule measured by test code (part C) |
| Content of the export, rebuild, promotion rows | the sources of the rows above; [White (2026)](../references/bibliography.md#white-2026) (6) for the self-interaction term | [G2](../notes/gausslet/g2-product-basis-notes.md) | [`GPB-EQ-102`](../derivations/gausslet/product-basis.md#gpb-eq-102), [`GPB-EQ-105`](../derivations/gausslet/product-basis.md#gpb-eq-105), [`GPB-EQ-107`](../derivations/gausslet/product-basis.md#gpb-eq-107) | [`GPB-EQ-001`](../formulation/gausslet/product-basis.md#gpb-eq-001)–[`GPB-EQ-007`](../formulation/gausslet/product-basis.md#gpb-eq-007) | the same | [G2](../design/gausslet-product.md#export), [clarified](../design/gausslet-product.md#implementation-d) | [`hamiltonian.hpp`](../../modules/gausslet_product/include/mahoqc/gausslet_product/hamiltonian.hpp) | [probe](../../modules/gausslet_product/tests/test_export.cpp), [checker of the export](../../tools/symbolic/export_gausslet.py), [checker of the rows](../../tools/symbolic/promote_gausslet.py) | [Part D record](../verification/gausslet-product.md#part-d-record) | Implemented, reviewed twice, corrected; last check of the corrections accepted on 2026-12-27 (part D) |

2026-12-27, exit review of G2, AI assistance: Pi, GPT 6.3 Astra (reviewer, read-only); Pi, Claude Opus 5.6 (judgement and corrections, in another session). One major, five minor findings and one nit, all on documents: statements on the CI, a check that was called open after its end, the meaning of two comparisons, two runs without a result, a diagnostic that was left out, and dates. All were applied. No equation, code, test, limit or measured number changed.
The reviewer read the [cited places](../verification/gausslet-product.md#correctness-questions) of White (2017) and White (2026) in text extracts of the published papers; the judge read Table I of White (2026) in the same way. This is no human sign-off. No QC implementation consulted, copied, translated or requested from AI; no external QC comparison.

2026-12-27, implementation of G2 D, AI assistance: Pi, Claude Opus 5.6. The exported value has the content that the accepted [design](../design/gausslet-product.md#export) lists; the statement on the self-interaction is that of the design, which was read against the source before. The rebuild and its checks are own work on the arrays of parts A and B. The rows of the promotion table use the energies and bounds of part A.
Written from the accepted MahoQC documents, the headers of G1 and G2 and mathematics. No new equation ID, source or default; no header of G1 and no frozen limit changed. The owner accepted five [choices](../verification/gausslet-product.md#d-plan) the same day.
Review the same day: a separate AI agent (Pi, GPT 6.3 Astra), read-only. Judgement and [corrections](../verification/gausslet-product.md#d-review): Pi, Claude Opus 5.6, in a session of its own. The new [checks](../design/gausslet-product.md#checks) use the relations of the accepted equations and of the G1 headers, which are unchanged. No QC implementation consulted, copied, translated or requested from AI; no known relevant prior exposure or external QC comparison.
Second look the same day: Pi, GPT 6.3 Astra, read-only. Second [corrections](../verification/gausslet-product.md#d-second): Pi, Claude Opus 5.6, in another session. The limits of [steps and windows](../design/gausslet-product.md#windows) are own algebra from the rules in the G1 headers; no equation, header of G1, A or B, or limit changed. The rest of the statement above holds for them too.
A last check by Pi, GPT 6.3 Astra asked for changes of wording only, entered by Claude Code (Claude Opus 5.6), which also ran the final tests.

2026-12-27, implementation of G2 C, AI assistance: Pi, Claude Opus 5.6. Test code only: the complete integrals of [`GPB-EQ-010`](../formulation/gausslet/product-basis.md#gpb-eq-010) by two own quadratures, the pair densities of [`GPB-EQ-110`](../derivations/gausslet/product-basis.md#gpb-eq-110), the cuts of [`GPB-EQ-113`](../derivations/gausslet/product-basis.md#gpb-eq-113) and the error [`GPB-EQ-009`](../formulation/gausslet/product-basis.md#gpb-eq-009).
The program began as a private cost pilot of the same day (Pi, Claude Opus 5.6). Written from the accepted MahoQC documents, the headers of G1 and G2 and mathematics. No new equation ID, source or default; no header of the library and no frozen limit changed. The owner accepted five [choices](../verification/gausslet-product.md#c-plan) for the tests the same day.
Reviewed the same day by Pi, GPT 6.3 Astra; judged and [corrected](../verification/gausslet-product.md#c-review) by Pi, Claude Opus 5.6; checked again and [corrected a second time](../verification/gausslet-product.md#c-recheck) by the same two. After the last check by the reviewer the orchestrating agent (Claude Opus 5.6) added the coverage check of the map tests and ran the final tests. The check of the reserve of $I^+$ follows an argument of the second check. The [independent evaluation](../verification/gausslet-product.md#c-samples) of the integrals and the use of the measured sum for $I^+$ come from the judgement; both rest on the equations named here, on interpolation with a truncated $\sin(\pi t)/(\pi t)$ and on the Schwarz inequality.
No QC implementation consulted, copied, translated or requested from AI; no known relevant prior exposure or external QC comparison.

2026-12-26, implementation of G2 B, AI assistance: Pi, Claude Opus 5.6. The interaction follows [`GPB-EQ-006`](../formulation/gausslet/product-basis.md#gpb-eq-006) and [`GPB-EQ-007`](../formulation/gausslet/product-basis.md#gpb-eq-007), with the estimates [`GPB-EQ-106`](../derivations/gausslet/product-basis.md#gpb-eq-106),
[`GPB-EQ-107`](../derivations/gausslet/product-basis.md#gpb-eq-107) and [`GPB-EQ-111`](../derivations/gausslet/product-basis.md#gpb-eq-111); [`GPB-EQ-108`](../derivations/gausslet/product-basis.md#gpb-eq-108) is evaluated by the tests only. The [design](../design/gausslet-product.md#implementation-b) states what the implementation decided. The checker uses the stored panels and
the functions of the checkers of G1 and its own panels in binary64, whose first form came from a private cost pilot of the same day (Pi, Claude Opus 5.6). Written from the accepted MahoQC documents, the headers of G1 and mathematics. No new equation, source or default; no header of G1 changed. No QC implementation consulted, copied, translated or requested from AI; no known relevant prior exposure or external QC comparison.

2026-12-26 and 27, review of G2 B, AI assistance: Pi, GPT-6.3 Astra (reviewer); Pi, Claude Opus 5.6 (judgement and corrections). One major finding: products of a dense element could leave the range, which gave a wrong element without an error; the evaluation now [keeps the range](../design/gausslet-product.md#dense-range). The [record](../verification/gausslet-product.md#b-review) lists the main corrections. From the MahoQC documents and mathematics only; no new equation, source or default; no header of G1 changed. No QC implementation consulted, copied, translated or requested from AI.

2026-12-27, second check of G2 B, AI assistance: Pi, GPT-6.3 Astra (reviewer); Pi, Claude Opus 5.6 (judgement and corrections). One major finding: the first correction of the dense elements lost a small term after larger ones that cancel. The sum now follows the plain operations bit by bit; the rule for leaving out an operand and its proof are elementary and own work ([design](../design/gausslet-product.md#dense-range)). The smallest normal number is accepted again where it is right.
A third check by Pi, GPT-6.3 Astra accepted the corrections with changes of wording and a wider range of exponents in one MPFR test, entered by Claude Code (Claude Opus 5.6).
The [record](../verification/gausslet-product.md#b-recheck) has the tests. From the MahoQC documents and mathematics only; no new equation, source or default; no limit and no header of G1 changed. No QC implementation consulted, copied, translated or requested from AI.

2026-12-26, implementation of G2 A, AI assistance: Pi, Claude Opus 5.6. The module `gausslet_product` follows [`GPB-EQ-001`](../formulation/gausslet/product-basis.md#gpb-eq-001) to
[`GPB-EQ-005`](../formulation/gausslet/product-basis.md#gpb-eq-005) and [`GPB-EQ-008`](../formulation/gausslet/product-basis.md#gpb-eq-008), with the estimates [`GPB-EQ-103`](../derivations/gausslet/product-basis.md#gpb-eq-103),
[`GPB-EQ-111`](../derivations/gausslet/product-basis.md#gpb-eq-111) and [`GPB-EQ-114`](../derivations/gausslet/product-basis.md#gpb-eq-114); the [design](../design/gausslet-product.md#implementation-a) states what the implementation decided. The program for
[`GPB-EQ-112`](../derivations/gausslet/product-basis.md#gpb-eq-112) uses recurrences of Legendre and Laguerre polynomials that are written out in its header and tested by one nucleus with an empty second focus. Written from the accepted MahoQC documents, the headers of G1 and mathematics; the private
prototype of the drafter of the design was read for its settings and its solver. No new equation, source or default; no header of G1 changed. No QC implementation consulted, copied, translated or requested from AI; no known relevant prior exposure or external QC comparison.

2026-12-26, review of G2 A, AI assistance: Pi, GPT 6.3 Astra; judgement and corrections: Pi, Claude Opus 5.6. The review found four major and six smaller points, all applied; the [record](../verification/gausslet-product.md#a-review) lists the four, the tests and the comparison of the selected probe outputs. Derivations keep their equations; one sentence on the
use of the traces was corrected. No limit and no header of G1 changed, and no output that was [compared](../verification/gausslet-product.md#a-review). No QC implementation consulted, copied, translated or requested from AI; no external QC comparison.

2026-12-26, second check of G2 A, AI assistance: Pi, GPT 6.3 Astra; judgement and corrections: Pi, Claude Opus 5.6. Two major and three minor points, all applied: plans cannot be assigned, the factors copy all data of a caller, sites, weights and indices are checked, and statements of the record are narrower ([record](../verification/gausslet-product.md#a-recheck)).
Pi, GPT 6.3 Astra rechecked the second corrections against the preceding version and accepted them with one change of wording, applied by Claude Code (Claude Opus 5.6). No equation, source, limit or header of G1 changed. No QC implementation consulted, copied, translated or requested from AI; no external QC comparison.

2026-12-26, G2 documents, first draft, AI assistance: Pi, Claude Opus 5.6. Notes, derivations, formulation, design, verification plan and the
symbolic program were drafted from the documents and public headers of G1, the cited places of two papers, and mathematics. A private prototype
with the G1 headers gave planning numbers; they are labeled as such and are not verification evidence. No production code.
A separate AI agent (Pi, GPT 6.3 Astra) reviewed the documents and rejected the first draft. Another run (Pi, Claude Opus 5.6, the model of the drafter) judged the findings, derived the disputed
bounds again, ran a second private pilot and entered the corrections. GPT 6.3 Astra checked them and rejected three points: the first-order allowance of the cuts, the incomplete uncertainty of the reference, and the rounding of the stored sum. Claude Opus 5.6 judged this
second list, replaced [`GPB-EQ-113`](../derivations/gausslet/product-basis.md#gpb-eq-113) by an allowance for cuts of any size, tested it with a third private program and entered the corrections.
No QC implementation consulted, copied, translated or requested from AI; no known relevant prior exposure or external QC comparison.
GPT 6.3 Astra then confirmed the changed equations and rejected three rules of the plan and the design: the count of charge roundings, a tolerance taken from the spread of the runs, and underflow in products of weights. The orchestrating agent (Claude Opus 5.6) corrected them;
a last check by GPT 6.3 Astra accepted the documents with one minor change, which is made. The owner accepted them on 2026-12-26.

## Gausslet line (G1)

| Topic | Literature | Notes | Derivation | Formulation | Symbolic checks | Design | Implementation | Tests | Verification | Status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Coordinate map, mapped basis, finite domain | [White and Stoudenmire (2019)](../references/bibliography.md#white-stoudenmire-2019); [Qiu and White (2021)](../references/bibliography.md#qiu-white-2021), after (3); [White and Lindsey (2023)](../references/bibliography.md#white-lindsey-2023), (A1) and the text after it; own bounds | [G1](../notes/gausslet/g1-mapped-integrals-notes.md) | [`GCM-EQ-101`](../derivations/gausslet/mapped-integrals.md#gcm-eq-101)–[`GCM-EQ-109`](../derivations/gausslet/mapped-integrals.md#gcm-eq-109) | [`GCM-EQ-001`](../formulation/gausslet/mapped-integrals.md#gcm-eq-001)–[`GCM-EQ-004`](../formulation/gausslet/mapped-integrals.md#gcm-eq-004) | [Map, one-leg identity, cusp scale](../../tools/symbolic/verify_mapped_gausslet.py); [`GCM-EQ-104`](../derivations/gausslet/mapped-integrals.md#gcm-eq-104) and [`GCM-EQ-107`](../derivations/gausslet/mapped-integrals.md#gcm-eq-107) without exact check | [G1](../design/gausslet-integrals.md) | [`map.hpp`](../../modules/gausslet/include/mahoqc/gausslet/map.hpp), [`mapped.hpp`](../../modules/gausslet/include/mahoqc/gausslet/mapped.hpp) | [map probe](../../modules/gausslet/tests/test_map.cpp), [map checker](../../tools/symbolic/map_gausslet.py), [basis probe](../../modules/gausslet/tests/test_one_body.cpp), [basis checker](../../tools/symbolic/integrate_gausslet.py) | [Part A record](../verification/gausslet-integrals.md#part-a-record), [Part C record](../verification/gausslet-integrals.md#part-c-record) | Implemented in one dimension |
| One-dimensional integrals, diagonal rule | [White (2017)](../references/bibliography.md#white-2017) p. 244102-8, (16), (17) sampling, (20) one-body, (23), (24) interaction; own quadrature analysis | [G1](../notes/gausslet/g1-mapped-integrals-notes.md) | [`GIN-EQ-101`](../derivations/gausslet/mapped-integrals.md#gin-eq-101)–[`GIN-EQ-117`](../derivations/gausslet/mapped-integrals.md#gin-eq-117) | [`GIN-EQ-001`](../formulation/gausslet/mapped-integrals.md#gin-eq-001)–[`GIN-EQ-005`](../formulation/gausslet/mapped-integrals.md#gin-eq-005) | [One-body part, pair factors, identities of the diagonal rule](../../tools/symbolic/verify_mapped_gausslet.py) | [G1](../design/gausslet-integrals.md#error-control) | [`mapped.hpp`](../../modules/gausslet/include/mahoqc/gausslet/mapped.hpp), [`one_body.hpp`](../../modules/gausslet/include/mahoqc/gausslet/one_body.hpp), [`primitives.hpp`](../../modules/gausslet/include/mahoqc/gausslet/primitives.hpp), [`pair.hpp`](../../modules/gausslet/include/mahoqc/gausslet/pair.hpp) | one-body [probe](../../modules/gausslet/tests/test_one_body.cpp) and [checker](../../tools/symbolic/integrate_gausslet.py), pair [probe](../../modules/gausslet/tests/test_pair.cpp), [checker](../../tools/symbolic/pair_gausslet.py) and [stored panels](../../modules/gausslet/tests/pair_panels.json) | [Part C record](../verification/gausslet-integrals.md#part-c-record), [Part D record](../verification/gausslet-integrals.md#part-d-record) | One-body integrals and pair factors implemented; diagonal rule proposed |
| Gaussian sum for the Coulomb kernel | [Beylkin and Monzón (2010)](../references/bibliography.md#beylkin-monzon-2010) Theorems 3 with (16), 5 and 6, Lemma 4, Sec. 3; [White and Lindsey (2023)](../references/bibliography.md#white-lindsey-2023), (B1)–(B3), other variable; own bounds of the alias error and of the merged term | [G1](../notes/gausslet/g1-mapped-integrals-notes.md) | [`CGS-EQ-101`](../derivations/gausslet/mapped-integrals.md#cgs-eq-101)–[`CGS-EQ-106`](../derivations/gausslet/mapped-integrals.md#cgs-eq-106) | [`CGS-EQ-001`](../formulation/gausslet/mapped-integrals.md#cgs-eq-001)–[`CGS-EQ-002`](../formulation/gausslet/mapped-integrals.md#cgs-eq-002) | [Sum](../../tools/symbolic/verify_mapped_gausslet.py) | [G1](../design/gausslet-integrals.md#sum-evaluation) | [`coulomb_sum.hpp`](../../modules/gausslet/include/mahoqc/gausslet/coulomb_sum.hpp) | [probe](../../modules/gausslet/tests/test_coulomb_sum.cpp), [checker](../../tools/symbolic/integrate_gausslet.py) | [Part B record](../verification/gausslet-integrals.md#part-b-record) | Implemented |

2026-12-26, closure of G1 (part E), AI assistance: Pi, Claude Opus 5.6. The [bank comparison](../../tools/symbolic/compare_gausslet.py) measures
W432, W652 and W872 on the G1 rows of the [promotion table](../verification/gausslet-integrals.md#promotion) with existing production code, the panels of part C and the
reference line of G0, after a [plan](../verification/gausslet-integrals.md#part-e-plan) with expected outcomes; see the
[record](../verification/gausslet-integrals.md#part-e-record) and the [exit criteria](../verification/gausslet-integrals.md#exit-criteria). The symbolic program gained exact checks of
[`GCM-EQ-106`](../derivations/gausslet/mapped-integrals.md#gcm-eq-106), [`GCM-EQ-108`](../derivations/gausslet/mapped-integrals.md#gcm-eq-108) and the two-leg expansion.
An AI-assisted exit review (Pi, GPT 6.3 astra) and a judgement of it (Pi, Claude Opus 5.6) followed on the same day. The corrections (Pi, Claude Opus 5.6) state assumptions
and the scope of the comparisons more exactly; no computation, limit or result changed.
An AI [second reading](../verification/gausslet-integrals.md#second-reading) (Pi, GPT 6.3 astra) compared the documents with the published papers. The citations and the
statements on what the papers contain were corrected after it (Claude Code, Claude Opus 5.6); no equation changed.
No new equation, source or production code, and no default. Developed from permitted MahoQC documents and code. No QC implementation
consulted, copied, translated or requested from AI; no known relevant prior exposure or external QC comparison.

2026-12-25, implementation of G1 D, AI assistance: Pi, Claude Opus 5.6. The estimate of the map follows
[`GCM-EQ-109`](../derivations/gausslet/mapped-integrals.md#gcm-eq-109). The pair factors follow
[`GIN-EQ-004`](../formulation/gausslet/mapped-integrals.md#gin-eq-004) by the nested sums
[`GIN-EQ-105`](../derivations/gausslet/mapped-integrals.md#gin-eq-105), with the exchanged sums and charges
[`GIN-EQ-107`](../derivations/gausslet/mapped-integrals.md#gin-eq-107) to
[`GIN-EQ-117`](../derivations/gausslet/mapped-integrals.md#gin-eq-117). No new equation was introduced; the
[design](../design/gausslet-integrals.md#pair-implementation) states what the implementation decided. A first
implementation of the same day was lost before it was committed. This one was written again from the committed documents;
of the first one only a short written account was known: two faults that its tests had missed, the halo of small sets of sites, and
two remarks on the record and the probe. An AI-assisted review followed on the same day and the correction of what it found, by Pi, Claude Opus 5.6, on 2026-12-26: decisions
on upper values, the ends of two searches and stronger checks, without a new equation. Developed from permitted MahoQC documents and code. No QC implementation
consulted, copied, translated or requested from AI; no known relevant prior exposure or external QC comparison.

2026-12-25, documents for G1 D, before the implementation, AI assistance: Pi, Claude Opus 5.6; the cost
pilot was checked by a second AI-assisted reading. The exchanged sums, their charges and the error of a pair
factor are [`GIN-EQ-107`](../derivations/gausslet/mapped-integrals.md#gin-eq-107) to
[`GIN-EQ-117`](../derivations/gausslet/mapped-integrals.md#gin-eq-117), the roundings of the map for each term
[`GCM-EQ-109`](../derivations/gausslet/mapped-integrals.md#gcm-eq-109). They are own derivations from
[`GIN-EQ-105`](../derivations/gausslet/mapped-integrals.md#gin-eq-105), the stored line of G0 and
[`GCM-EQ-102`](../derivations/gausslet/mapped-integrals.md#gcm-eq-102); no new source. See the
[design](../design/gausslet-integrals.md#pair-factors) and the
[plan with the pilot](../verification/gausslet-integrals.md#part-d-plan). No new normative equation, no
external comparison; no QC implementation consulted. An AI-assisted review (Pi, GPT 6.3 astra) asked for
changes; the corrections of the finite displacements, the arithmetic of the bounds, the prototype budget
and the test plan followed on the same day (Pi, Claude Opus 5.6). A second reading by the same reviewer led to
the final rules for steps, arithmetic of the bounds, tails and tests (Pi, Claude Opus 5.6).

2026-12-25, correction of G1 C, AI assistance: Pi, Claude Opus 5.6; review and judgement also
AI-assisted. Estimates for finite displacements, a limit for the variation of the density between
nodes and a charge for peaks hidden from rule V follow from
[`GCM-EQ-101`](../derivations/gausslet/mapped-integrals.md#gcm-eq-101) and
[`GCM-EQ-102`](../derivations/gausslet/mapped-integrals.md#gcm-eq-102); see the
[design](../design/gausslet-integrals.md#finite-displacements) and the
[record](../verification/gausslet-integrals.md#part-c-correction). No new normative equation, source
or external comparison; no QC implementation consulted.

2026-12-24, G1 C, AI assistance: Pi, Claude Opus 5.6. Weights, position powers, kinetic energy and
Gaussian factors follow [`GCM-EQ-002`](../formulation/gausslet/mapped-integrals.md#gcm-eq-002) and
[`GIN-EQ-001`](../formulation/gausslet/mapped-integrals.md#gin-eq-001) to
[`GIN-EQ-003`](../formulation/gausslet/mapped-integrals.md#gin-eq-003), with first steps from
[`GIN-EQ-104`](../derivations/gausslet/mapped-integrals.md#gin-eq-104) and the tail of the kinetic energy from
[`GCM-EQ-101`](../derivations/gausslet/mapped-integrals.md#gcm-eq-101). No new equation was
introduced; the [design](../design/gausslet-integrals.md#error-control) states the numerical conventions
and error estimates. Developed from permitted MahoQC documents and code. No QC
implementation consulted, copied, translated or requested from AI; no known relevant prior
exposure or external QC comparison.

2026-12-24, G1 B, AI assistance: Pi, Claude Opus 5.6. The Gaussian sum follows
[`CGS-EQ-001`](../formulation/gausslet/mapped-integrals.md#cgs-eq-001) and
[`CGS-EQ-002`](../formulation/gausslet/mapped-integrals.md#cgs-eq-002) with the step of
[`CGS-EQ-102`](../derivations/gausslet/mapped-integrals.md#cgs-eq-102). No new equation was
introduced; the [design](../design/gausslet-integrals.md#sum-evaluation) states the numerical conventions
and the rounding estimate. A review of the same day led to a range-safe form of the merged bound, `expm1` and `log1p` of the
[core module](../design/scalar-types.md) and new counts; the equations are unchanged. Developed from permitted MahoQC documents and code. No QC
implementation consulted, copied, translated or requested from AI; no known relevant prior
exposure or external QC comparison.

2026-12-24, G1 A, AI assistance: Pi, Claude Opus 5.6. The map, its inverse, the
alignment and the site range follow [`GCM-EQ-001`](../formulation/gausslet/mapped-integrals.md#gcm-eq-001),
[`GCM-EQ-003`](../formulation/gausslet/mapped-integrals.md#gcm-eq-003),
[`GCM-EQ-004`](../formulation/gausslet/mapped-integrals.md#gcm-eq-004) and the bound
[`GCM-EQ-102`](../derivations/gausslet/mapped-integrals.md#gcm-eq-102). No new equation was
introduced; the [design](../design/gausslet-integrals.md#stored-map) states the numerical conventions.
Developed from permitted MahoQC documents and code. No QC implementation
consulted, copied, translated or requested from AI; no known relevant prior
exposure or external QC comparison.

2026-12-24, G1 documents, AI assistance: Pi, Claude Opus 5.6. Notes, derivations,
formulation, design and verification plan were drafted from the sources above and from
mathematics; no program source was consulted and no coefficient was copied. Private
numerical probes fixed the parameters. Their results in the notes are not verification
evidence. An AI review (Pi, Claude Opus 5.6) and an independent AI judgement (Pi,
GPT-6.3 Astra) followed on the same day. The corrections were made by Pi, Claude Opus 5.6,
from that judgement, the listed sources and mathematics. An AI recheck (Pi, GPT-6.3 Astra)
gave eight findings, corrected by Pi, Claude Opus 5.6, after its own calculation of each.
There is no implementation. A second AI recheck (same reader) found no blocker or major
point; its three minor points were applied by the orchestrating agent. Owner acceptance comes with G1.

## Gausslet line (G0)

| Topic | Literature | Notes | Derivation | Formulation | Symbolic checks | Design | Implementation | Tests | Verification | Status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Ternary bank and angle classes | [Evenbly and White (2018)](../references/bibliography.md#evenbly-white-2018) (1), Fig. 5, (38)–(48); [White (2017)](../references/bibliography.md#white-2017) Sec. IV | [G0](../notes/gausslet/g0-gausslet-notes.md) | [`TWV-EQ-101`](../derivations/gausslet/gausslet.md#twv-eq-101)–[`TWV-EQ-105`](../derivations/gausslet/gausslet.md#twv-eq-105) | [`TWV-EQ-001`](../formulation/gausslet/gausslet.md#twv-eq-001)–[`TWV-EQ-004`](../formulation/gausslet/gausslet.md#twv-eq-004) | [Exact rings and depth two](../../tools/symbolic/verify_gausslet.py); [discrete checks](../../tools/symbolic/refine_gausslet.py) | [Circuit](../design/gausslet.md), [solver](../design/gausslet.md#solver) | [A](../../modules/gausslet/include/mahoqc/gausslet/circuit.hpp), [instantiations](../../modules/gausslet/src/circuit.cpp), [v1 replay](../../modules/gausslet/src/discovery.cpp) | [Finite maps and column probe](../../modules/gausslet/tests/test_circuit.cpp), [replay probe](../../modules/gausslet/tests/test_discovery.cpp), [isolation](../../tools/symbolic/isolate_gausslet.py) | [A, B0, B](../verification/gausslet.md#parts) | Eight v1 banks; W1092 extended, unresolved |
| Fine Gram inverse, finite refinement, sampling | [White (2017)](../references/bibliography.md#white-2017) (8)–(25); independent full-grid error analysis | [G0](../notes/gausslet/g0-gausslet-notes.md) | [`GLT-EQ-101`](../derivations/gausslet/gausslet.md#glt-eq-101)–[`GLT-EQ-109`](../derivations/gausslet/gausslet.md#glt-eq-109) | [`GLT-EQ-001`](../formulation/gausslet/gausslet.md#glt-eq-001)–[`GLT-EQ-005`](../formulation/gausslet/gausslet.md#glt-eq-005) | [Independent numerical oracle](../../tools/symbolic/orthogonalize_gausslet.py), not symbolic; [evaluator and measurement checker](../../tools/symbolic/measure_gausslet.py), also numerical | [Line](../design/gausslet.md) | [Preparation](../../modules/gausslet/src/cascade.cpp), [certificate](../../modules/gausslet/src/certificate.hpp), [Gram row](../../modules/gausslet/include/mahoqc/gausslet/gram.hpp), [transfer](../../modules/gausslet/include/mahoqc/gausslet/transfer.hpp), [evaluator](../../modules/gausslet/include/mahoqc/gausslet/line.hpp), [polynomial records](../../modules/gausslet/include/mahoqc/gausslet/measure.hpp), [fit](../../modules/gausslet/include/mahoqc/gausslet/fit.hpp), [smooth functions](../../modules/gausslet/include/mahoqc/gausslet/smooth.hpp), [locality](../../modules/gausslet/include/mahoqc/gausslet/locality.hpp) | [Line probe](../../modules/gausslet/tests/test_line.cpp), [measurement probe](../../modules/gausslet/tests/test_measure.cpp) | [C](../verification/gausslet.md#part-c-record), [D](../verification/gausslet.md#part-d-record) | C and D implemented and reviewed; accepted 2026-12-24 |

2026-12-24, G0 accepted by the owner at commit `5acb924`, after the exit review
below.

2026-12-24, G0 exit review and its documentation fixes, AI assistance: Pi,
Claude Opus 5.6. The [second reading](../verification/gausslet.md#second-reading)
of the two papers is recorded. Two error bounds that existed only as code
comments and design text now have derivations:
[`GLT-EQ-108`](../derivations/gausslet/gausslet.md#glt-eq-108) for
[`fit.hpp`](../../modules/gausslet/include/mahoqc/gausslet/fit.hpp) and
[`GLT-EQ-109`](../derivations/gausslet/gausslet.md#glt-eq-109) for
[`locality.hpp`](../../modules/gausslet/include/mahoqc/gausslet/locality.hpp).
They were written after the code and compared with it term by term; no charge
was missing for inputs that satisfy
[GLT-AS-002](../derivations/gausslet/gausslet.md#glt-as-002) and the rank
conditions. The product identity below
[`GLT-EQ-106`](../derivations/gausslet/gausslet.md#glt-eq-106) became
[`GLT-EQ-107`](../derivations/gausslet/gausslet.md#glt-eq-107), used by
[`smooth.hpp`](../../modules/gausslet/include/mahoqc/gausslet/smooth.hpp).
The derivations are MahoQC's own, from elementary analysis; no published error
estimate or implementation was consulted for them. A second check, by Pi with
GPT-6.3 Astra, found that the code did not verify those conditions for factors
supplied by the caller. They are now checked, together with other unchecked
arguments of the part C and D headers; see
[preconditions](../verification/gausslet.md#exit-preconditions). Otherwise only
comments changed in code. No QC implementation consulted, copied, translated or requested from
AI; no known relevant prior exposure or external QC comparison.

2026-12-23, G0 D, AI assistance: Pi, Claude Opus 5.6. The evaluator evaluates
[`GLT-EQ-003`](../formulation/gausslet/gausslet.md#glt-eq-003) and its two
derivatives on the certified part C line; signed integrals and moments follow
[`GLT-EQ-004`](../formulation/gausslet/gausslet.md#glt-eq-004) and
[`GLT-EQ-104`](../derivations/gausslet/gausslet.md#glt-eq-104), the sampled
sum [`GLT-EQ-005`](../formulation/gausslet/gausslet.md#glt-eq-005), the comb
[`GLT-EQ-105`](../derivations/gausslet/gausslet.md#glt-eq-105). Overlaps use
the part C table and its [error model](../verification/gausslet.md#gram-error-model)
without a second formula. No new equation was introduced; the
[design](../design/gausslet.md) states the charges and the numerical methods
(Taylor sums, truncated least squares, Clenshaw–Curtis quadrature). The checker shares no
code with production but reuses named helpers of the earlier verifiers. See
the [D record](../verification/gausslet.md#part-d-record). Developed from
permitted MahoQC documents and code. No published parameters or QC
implementation consulted, copied, translated or requested from AI; no known
relevant prior exposure or external QC comparison.

2026-12-22 and 2026-12-23, G0 C, AI assistance: implementation and fixes Pi,
Claude Opus 5.6; review judgement Pi, GPT 6.3 astra. The
[line interface](../../modules/gausslet/include/mahoqc/gausslet/cascade.hpp)
and its implementation follow [`GLT-EQ-002`](../formulation/gausslet/gausslet.md#glt-eq-002),
[`GLT-EQ-003`](../formulation/gausslet/gausslet.md#glt-eq-003) and
[`GLT-EQ-101`](../derivations/gausslet/gausslet.md#glt-eq-101)–[`GLT-EQ-103`](../derivations/gausslet/gausslet.md#glt-eq-103)
and the C design; the destination row follows the
[error model](../verification/gausslet.md#gram-error-model), written before
its code. Inputs are the certified part B banks from the unchanged
B0 dyadics. See the [C record](../verification/gausslet.md#part-c-record)
for measurements and limits. Developed from permitted MahoQC documents and
code. No published parameters or QC implementation consulted, copied,
translated or requested from AI; no known relevant prior exposure or
external QC comparison.

2026-12-22, G0 B, AI assistance: Pi, GPT 6.3 astra. The
[refinement interface](../../modules/gausslet/include/mahoqc/gausslet/refinement.hpp),
[guarded solver](../../modules/gausslet/src/discovery.cpp),
[iteration policy](../../modules/gausslet/src/refinement_control.hpp),
[moment sums](../../modules/gausslet/include/mahoqc/gausslet/moment.hpp),
[private native check](../../modules/gausslet/tests/native.hpp),
[probe](../../modules/gausslet/tests/test_bank.cpp) and independent integer
interval checks follow the linked ternary equations and B design. Inputs
are the unchanged B0 dyadics only. See the [B record](../verification/gausslet.md#part-b-record)
for v1 exhaustion reproduction, discrete exactness and limitations. Developed
from permitted MahoQC documents and code. No published parameters or QC
implementation consulted, copied, translated or requested from AI; no
known relevant prior exposure or external QC comparison.

2026-12-21, G0 B0, AI assistance: Pi, GPT 6.3 astra. The
[replay interface](../../modules/gausslet/include/mahoqc/gausslet/discovery.hpp),
[records](../../modules/gausslet/tests/isolators.json) and polynomial
checker were developed from the linked MahoQC equations, v1 design and
verification plan. Review fixes (Pi, GPT 6.3 astra) added exact dyadic
frame, step and trial audits and pinned both evidence vectors without
changing the search or the stored records. The dyadics are new outputs of deterministic MPFR
searches, never seeds. No published parameters, external QC implementation,
comparison or source-derived test data used, copied, translated or requested;
no known relevant prior exposure. See the [B0 record](../verification/gausslet.md#part-b0-record).

2026-12-21, G0 A, AI assistance: Pi, GPT 6.3 astra. The circuit, finite
maps and verification were developed from the linked MahoQC documents and
independent integer arithmetic, not published parameters. No other QC
implementation consulted, copied, translated or requested from AI; no known
relevant prior exposure. No external program comparison. See the
[part A record](../verification/gausslet.md#part-a-record).

2026-12-21, G0 documents and review revisions only; AI assistance: Pi, GPT 6.3 astra.
The [strip estimate](../derivations/gausslet/gausslet.md#glt-eq-102) and
[transfer budgets](../design/gausslet.md#precision) are proposed, not measured.
Bounded [branch isolation](../verification/gausslet.md#isolation) and the
continuous cost pilot were pending at that date. Record decisions, oracle evidence,
measurements and failures here as each gate is reviewed.
Permitted published mathematics and MahoQC documents only. No external QC
source consulted, copied or translated; no relevant prior source exposure
known for this work. No imported numerical tables, implementation, scientific
test results or external program comparisons. Scientific and owner review
pending. Later-line readings are identified in the [notes](../notes/gausslet/g0-gausslet-notes.md).

## Black-box validation

M4 part D (2026-12-13 JST): [regressions](../../regressions/M000004/README.md),
[samples](../../samples/M000004/README.md), [same-type symmetry checks](../../tools/mahoqc_regression/symmetry_checks.py),
[executable and paired spectrum checks](../../apps/scf/tests/symmetry_cases.py)
and [calibration](../verification/symmetry.md#implementation-record-part-d)
use the MahoQC A–C sources listed above and M3 verification conventions.
AI-assisted, no known relevant prior exposure, no new literature review,
no implementation copied or translated. Only documented public API and
observable outputs of the separate validator were used. No external result
is a source for A–C.

M3 part D supplies [regressions](../../regressions/M000003/README.md),
[samples](../../samples/M000003/README.md), and the
[cross-type check](../verification/scf.md#cross-type-comparison).
The [implementation record](../verification/scf.md#implementation-record-part-d)
traces the self references to the committed RHF, UHF and ROHF executables.
Part D does not change their formulations or independent oracles.

The [M3 PySCF comparison](../verification/scf.md#black-box-comparison) checked
all ten energies and both UHF spin diagnostics after matching the AO basis
and occupied branches.

External programs used as black-box numerical validators, recorded
separately from the derivations ([`AGENTS.md`](../../AGENTS.md), "Black-box
external validation"). External agreement is a cross-check, not
verification of the formulation; no source code of the external program was
read.

| Topic | External program | Inputs | Tool | Record | Result |
| --- | --- | --- | --- | --- | --- |
| Metric step: molecules that M9 refused | PySCF 2.15.1 | RHF butadiyne (MP2) and acetylene (CCSD(T), frozen core), 6-31G, binary64, projected bohr | Functions of [`compare-mp2.py`](../../tools/blackbox/compare-mp2.py) and [`compare-cc.py`](../../tools/blackbox/compare-cc.py), called with these two systems by a driver outside the repository | [Results](../verification/scf.md#metric-external) | Five energies each, within the limits of M6 and M9 |
| M9 CCSD and CCSD(T) | PySCF 2.15.1 | [RHF water at two distances and N2, UHF NH2](../../regressions/M000009/README.md), all electrons and frozen core; cc-pVDZ and 6-31G, binary64, projected bohr | [Offline tool](../../tools/blackbox/compare-cc.py) | [Part G results](../verification/cc.md#external-cc-results) | Seven systems, five energies each, within fixed limits; ROHF not compared, because its treatment is not documented |
| M8 density matrices of CI roots | PySCF 2.15.1 | RHF water (full CI, CASCI, CISD), ROHF O2 triplet; spherical STO-3G, binary64, projected bohr | [Offline tool](../../tools/blackbox/compare-rdm.py) | [Part F results](../verification/rdm.md#external-rdm-results) | Orders 1 and 2, orders 3 and 4 of water full CI and CASCI, occupations and lowest eigenvalues within fixed limits; transition matrices only through quantities unchanged by transposition; no T1, T2, T2' and no ROHF CISD |
| M7 CI and FCIDUMP | PySCF 2.15.1 | RHF water, ROHF N and O2; spherical STO-3G, binary64, projected bohr | [Offline tool](../../tools/blackbox/compare-ci.py) | [Part G measurements](../verification/ci.md#external-ci) | Full CI, RHF CISD, both RHF CIS spectra, CASCI and full CI from the exported file within fixed limits; no ROHF CIS/CISD comparison |
| M6 conventional MP2 | PySCF 2.15.1 | [RHF H2 and water (both freezes), UHF Li, OH and O2](../../regressions/M000006/README.md), spherical STO-3G, binary64 | [Offline tool](../../tools/blackbox/compare-mp2.py) | [Part E measurements](../verification/mp2.md#external-mp2) | Six matched HF, correlation, total, SS and OS comparisons within limits; individual AA and BB not compared externally |
| M5 gradients, stationarity, Hessians and projected spectra | PySCF 2.15.1 | Water RHF, OH UHF and ROHF, spherical STO-3G, binary64 | [Offline tool](../../tools/blackbox/compare-gradients.py) | [Measurements and tightening](../verification/gradients.md#black-box-comparison-plan) | Final D8 limits met; preliminary ROHF difference miss recorded; optimized energies not compared |
| Point groups, restricted labels, occupied spaces, energies and UHF spin (M4) | PySCF 2.15.1 | [Enabled M4 successes](../../regressions/M000004/README.md), projected bohr, binary64 | [Offline comparison](../../tools/blackbox/compare-symmetry.py) | [External evidence](../verification/symmetry.md#part-d-external-evidence) | Two standalone AO checks and 22 matched SCF comparisons; four different core starts recorded separately |
| Overlap, kinetic-energy, nuclear-attraction, and electron-repulsion integrals over Cartesian and solid-harmonic functions (M2) | PySCF 2.15.1, through its documented user interface (owner decision of 2026-12-10) | Nine cases of [`regressions/M000002/`](../../regressions/M000002/README.md), binary64 | [`compare-integrals.py`](../../tools/blackbox/compare-integrals.py) (not part of CTest) | [Black-box comparison](../verification/integrals.md#black-box-comparison) (2026-12-10) | No disagreement in 448 checks; one result above rounding level and within the a priori bound, recorded as not investigated |
| RHF, UHF and ROHF total energies and UHF spin squared (M3) | PySCF 2.15.1, through its documented user interface (owner decision of 2026-12-11) | Ten successful cases of [`regressions/M000003/`](../../regressions/M000003/README.md), binary64 | [`compare-scf.py`](../../tools/blackbox/compare-scf.py) (not part of CTest) | [Black-box comparison](../verification/scf.md#black-box-comparison) (2026-12-11) | Ten energies and both UHF spin diagnostics agree within the approved tolerances on matched branches |

<a id="m10-solver-provenance"></a>
**2026-12-27, code of part B, step 1.** Pi, Claude Opus 5.6 wrote the linear solver, its tests, the generator of the exact steps and the record from the [design](../design/linear-algebra.md#symmetric-solver), the [formulation](../formulation/linalg/minimum-residuals.md) with its [derivation](../derivations/linalg/minimum-residuals.md), the [plan](../verification/mp2-gradients.md#solver-tests) and the exact program of the derivation. No paper was opened and no new literature was used.
No implementation of this or a similar solver was opened, in a quantum chemistry program or elsewhere, and nothing was copied or translated. The model may have met such code in its training; the names, the order of the operations, the scaled norms, the cut and the table of outcomes are those of the MahoQC documents.
Reviewed the same day by GPT 6.3 Astra and corrected after a judgement by Pi, Claude Opus 5.6, under the same rules. The two systems with known Lanczos vectors have an own derivation, in the [generator](../../tools/reference/symmetric-solver-test-values.py).
